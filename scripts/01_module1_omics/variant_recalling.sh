#!/usr/bin/env bash
# Independent variant re-calling: ACV (CP167169) vs NCP reference (CP167167).
# Corrected: DP filter dropped to >=1, --ploidy 1, base-quality filters loosened.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
REF="$ROOT/data/raw/ncbi_genomes/CP167167.fasta"
QRY="$ROOT/data/raw/ncbi_genomes/CP167169.fasta"
GFF="$ROOT/results/tables/CP167167_genes.gff"
OUT="$ROOT/results/variants"
mkdir -p "$OUT"

echo "=== Step 1: index reference ==="
samtools faidx "$REF"

echo "=== Step 2: align ACV to NCP reference ==="
minimap2 -ax asm5 -t 8 "$REF" "$QRY" 2>/dev/null \
  | samtools sort -@ 8 -o "$OUT/acv_vs_ncp.bam" -
samtools index "$OUT/acv_vs_ncp.bam"

echo "=== Step 3a: RAW calls (no filter) — diagnostic ==="
bcftools mpileup -f "$REF" -a AD,DP --max-depth 10000 -Q 0 -q 0 \
    "$OUT/acv_vs_ncp.bam" \
  | bcftools call -mv --ploidy 1 -Ov 2>/dev/null \
  > "$OUT/raw_calls.vcf"
N_RAW=$(bcftools view -H "$OUT/raw_calls.vcf" | wc -l)
echo "  RAW variant count: $N_RAW"
if [[ $N_RAW -eq 0 ]]; then
  echo "  [FATAL] bcftools cannot call asm5 variants — switch to MUMmer"
  exit 1
fi
echo "  first 10 raw calls:"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\n' "$OUT/raw_calls.vcf" | head -10 | sed 's/^/    /'

echo "=== Step 3b: filtered calls (QUAL>=20, DP>=1) ==="
bcftools filter -i 'QUAL>=20 && INFO/DP>=1' -Ov "$OUT/raw_calls.vcf" \
  > "$OUT/acv_vs_ncp.vcf"
N_TOTAL=$(bcftools view -H "$OUT/acv_vs_ncp.vcf" | wc -l)
N_SNP=$(bcftools view -H -v snps "$OUT/acv_vs_ncp.vcf" | wc -l)
N_INDEL=$(bcftools view -H -v indels "$OUT/acv_vs_ncp.vcf" | wc -l)
echo "  PASS variants: $N_TOTAL  (SNPs: $N_SNP, indels: $N_INDEL)"

echo "=== Step 4: all PASS variants listed ==="
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%INFO/DP\n' "$OUT/acv_vs_ncp.vcf" \
  > "$OUT/variants_all.tsv"
column -t "$OUT/variants_all.tsv" | head -30

echo "=== Step 5: annotate variants against Prodigal CDS ==="
python3 - <<'PY' "$OUT/acv_vs_ncp.vcf" "$GFF" "$OUT/variants_annotated.tsv"
import sys, csv
from collections import Counter
vcf, gff, outtsv = sys.argv[1:]

cds = []
with open(gff) as f:
    for line in f:
        if line.startswith('#'): continue
        p = line.rstrip('\n').split('\t')
        if len(p) < 9 or p[2] != 'CDS': continue
        attrs = dict(x.split('=',1) for x in p[8].split(';') if '=' in x)
        cds.append({'start': int(p[3]), 'end': int(p[4]),
                    'strand': p[6], 'id': attrs.get('ID', '?')})

def find_cds(pos):
    for c in cds:
        if c['start'] <= pos <= c['end']:
            return c
    return None

rows = []
with open(vcf) as f:
    for line in f:
        if line.startswith('#'): continue
        p = line.rstrip('\n').split('\t')
        pos = int(p[1])
        c = find_cds(pos)
        rows.append({'pos': pos, 'ref': p[3], 'alt': p[4], 'qual': p[5],
                     'gene_id': c['id'] if c else 'intergenic',
                     'strand': c['strand'] if c else '.'})

with open(outtsv, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pos','ref','alt','qual','gene_id','strand'], delimiter='\t')
    w.writeheader(); w.writerows(rows)

print(f"  annotated {len(rows)} variants -> {outtsv}")
intra = sum(1 for r in rows if r['gene_id'] != 'intergenic')
print(f"  intragenic: {intra}   intergenic: {len(rows)-intra}")
print(f"  genes hit:")
for gid, n in Counter(r['gene_id'] for r in rows if r['gene_id'] != 'intergenic').most_common():
    print(f"    {gid}  ({n} variant(s))")
PY

echo "=== Step 6: reconcile vs paper ==="
echo "  Paper Abstract: 9 SNPs + 2 deletions = 11"
echo "  Paper Results:  15 SNPs + 2 deletions = 17"
echo "  Called here:    $N_SNP SNPs + $N_INDEL indels = $N_TOTAL"
if [[ $N_SNP -ge 13 && $N_SNP -le 20 ]]; then
  echo "  → consistent with Results (15 SNP count)"
elif [[ $N_SNP -ge 7 && $N_SNP -le 11 ]]; then
  echo "  → consistent with Abstract (9 SNP count)"
else
  echo "  → neither; inspect variants_all.tsv and raw_calls.vcf"
fi

echo "=== DONE ==="

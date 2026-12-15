#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PANEL="$ROOT/data/reference/infantis_panel"
mkdir -p "$PANEL"
cd "$PANEL"

echo "=== Step 1: find S. Infantis assemblies ==="
esearch -db assembly -query 'Salmonella enterica[Organism] AND Infantis[All Fields] AND latest[filter]' \
  | efetch -format docsum \
  | xtract -pattern DocumentSummary -element AssemblyAccession AssemblyStatus \
  > infantis_assemblies.tsv
echo "  Total hits: $(wc -l < infantis_assemblies.tsv)"
head -10 infantis_assemblies.tsv | column -t

awk -F'\t' '$2 ~ /Complete|Chromosome/ {print $1}' infantis_assemblies.tsv | head -8 > infantis_selected.txt
echo "  Selected: $(wc -l < infantis_selected.txt)"
cat infantis_selected.txt

echo "=== Step 2: download assemblies ==="
while IFS= read -r acc; do
  [[ -z "$acc" ]] && continue
  [[ -f "${acc}.fna" ]] && { echo "  [skip] $acc"; continue; }
  echo "  [fetch] $acc"
  if datasets download genome accession "$acc" --include genome --filename "${acc}.zip" 2>/dev/null; then
    unzip -o -q "${acc}.zip" -d "tmp_${acc}" 2>/dev/null || true
    find "tmp_${acc}" -name '*.fna' -exec cp {} "${acc}.fna" \; 2>/dev/null || true
    rm -rf "tmp_${acc}" "${acc}.zip"
  else
    echo "  [warn] $acc failed"
  fi
done < infantis_selected.txt

echo "=== Step 3: add NCP, ACV, LT2 ==="
cp "$ROOT/data/raw/ncbi_genomes/CP167167.fasta" NCP.fna
cp "$ROOT/data/raw/ncbi_genomes/CP167169.fasta" ACV.fna
LT2=$(find "$ROOT/data/reference/lt2/ncbi" -name '*.fna' 2>/dev/null | head -1 || true)
if [[ -n "$LT2" ]]; then cp "$LT2" LT2_Typhimurium.fna; else
  datasets download genome accession GCF_000006945.2 --include genome --filename lt2.zip
  unzip -o -q lt2.zip -d lt2_tmp && find lt2_tmp -name '*.fna' -exec cp {} LT2_Typhimurium.fna \;
  rm -rf lt2_tmp lt2.zip
fi

echo "=== Step 4: FastANI ==="
: > ANI_table.tsv
for q in *.fna; do
  [[ "$q" == "NCP.fna" ]] && continue
  name=$(basename "$q" .fna)
  fastani -q "$q" -r NCP.fna -o "ani_${name}.txt" --minFraction 0.5 2>/dev/null || continue
  [[ -s "ani_${name}.txt" ]] && awk -F'\t' -v n="$name" '{print n"\t"$3}' "ani_${name}.txt" >> ANI_table.tsv
done

echo "=== Step 5: ANI table ==="
sort -k2,2gr ANI_table.tsv | column -t

echo "=== Step 6: interpretation ==="
python3 - <<'PY'
import csv, os
if not os.path.exists("ANI_table.tsv"):
    print("  no table"); raise SystemExit
rows = [(r[0], float(r[1])) for r in csv.reader(open("ANI_table.tsv"), delimiter="\t") if len(r)>=2 and r[1]]
if not rows: print("  empty"); raise SystemExit
acv = [a for n,a in rows if n=="ACV"]
lt2 = [a for n,a in rows if n=="LT2_Typhimurium"]
inf = [(n,a) for n,a in rows if n not in ("ACV","LT2_Typhimurium")]
if acv: print(f"  NCP vs ACV: {acv[0]:.3f}%")
if inf:
    print(f"  NCP vs Infantis panel:")
    for n,a in sorted(inf,key=lambda x:-x[1]): print(f"    {n}: {a:.3f}%")
    print(f"  >=99% to NCP: {sum(1 for _,a in inf if a>=99.0)}/{len(inf)}")
if lt2: print(f"  NCP vs LT2: {lt2[0]:.3f}%")
PY
echo "=== DONE ==="

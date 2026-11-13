#!/usr/bin/env python3
"""Annotate MUMmer show-snps output against Prodigal CDS.
Fixes: correct parsing of indented MUMmer lines; gene lookup via DIAMOND
to LT2 reference (not by Prodigal gene name, which is 1_N format)."""
import sys, csv, subprocess
from collections import Counter
from pathlib import Path

snps_tsv = "/mnt/data/salmonella_twin/results/variants/mummer/snps.tsv"
gff_path = "/mnt/data/salmonella_twin/results/tables/CP167167_genes.gff"
out_tsv  = "/mnt/data/salmonella_twin/results/variants/variants_annotated.tsv"
LT2_FAA  = "/mnt/data/salmonella_twin/data/reference/lt2/ncbi/ncbi_dataset/data/GCF_000006945.2/protein.faa"
NCP_FAA  = "/mnt/data/salmonella_twin/results/tables/CP167167_proteins.faa"
WORKDIR  = "/mnt/data/salmonella_twin/data/processed/lookup"

Path(WORKDIR).mkdir(parents=True, exist_ok=True)

# --- load CDS ----------------------------------------------------------------
cds = []
with open(gff_path) as f:
    for line in f:
        if line.startswith('#'): continue
        p = line.rstrip('\n').split('\t')
        if len(p) < 9 or p[2] != 'CDS': continue
        attrs = dict(x.split('=',1) for x in p[8].split(';') if '=' in x)
        cds.append({
            'start': int(p[3]), 'end': int(p[4]),
            'strand': p[6], 'id': attrs.get('ID', '?'),
        })
print(f"Loaded {len(cds)} CDS from Prodigal GFF")

def find_cds(pos):
    for c in cds:
        if c['start'] <= pos <= c['end']:
            return c
    return None

# --- parse snps.tsv (FIX: do not skip indented data lines) -------------------
rows = []
with open(snps_tsv) as f:
    for line in f:
        s = line.strip()
        if not s: continue
        # Header / meta lines
        if s.startswith('/') or s.startswith('NUCMER') or s.startswith('[P1]') \
           or s.startswith('==') or s.startswith('[BUFF]'):
            continue
        # Try to parse first token as integer
        parts = line.split()
        if len(parts) < 4: continue
        try:
            p1 = int(parts[0])
            p2 = int(parts[3])
        except (ValueError, IndexError):
            continue
        ref = parts[1]; qry = parts[2]
        if ref != "." and qry != ".":
            vtype = "SNP"
        elif qry == ".":
            vtype = "deletion"   # present in ref, absent in qry
        else:
            vtype = "insertion"  # absent in ref, present in qry
        c = find_cds(p1)
        rows.append({
            'pos_ref': p1, 'pos_qry': p2,
            'ref_base': ref, 'qry_base': qry,
            'type': vtype,
            'gene_id': c['id'] if c else 'intergenic',
            'strand':  c['strand'] if c else '.',
            'gene_start': c['start'] if c else '',
            'gene_end':   c['end']   if c else '',
        })

with open(out_tsv, 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=['pos_ref','pos_qry','ref_base','qry_base','type',
                                       'gene_id','strand','gene_start','gene_end'], delimiter='\t')
    w.writeheader(); w.writerows(rows)

print(f"\nTotal variants parsed: {len(rows)}")
print(f"  SNPs:       {sum(1 for r in rows if r['type']=='SNP')}")
print(f"  deletions:  {sum(1 for r in rows if r['type']=='deletion')}")
print(f"  insertions: {sum(1 for r in rows if r['type']=='insertion')}")
print(f"  intragenic: {sum(1 for r in rows if r['gene_id']!='intergenic')}")
print(f"  intergenic: {sum(1 for r in rows if r['gene_id']=='intergenic')}")

print("\nAll variants:")
for r in rows:
    print(f"  pos {r['pos_ref']:>8}  {r['ref_base']}->{r['qry_base']:3}  {r['type']:10}  gene={r['gene_id']}")

print("\nGenes hit (by variant count):")
for gid, n in Counter(r['gene_id'] for r in rows if r['gene_id'] != 'intergenic').most_common():
    print(f"  {gid}  ({n})")

# ---------------------------------------------------------------------------
# Gene lookup: DIAMOND the 11 LT2 proteins against Prodigal NCP proteins.
# This gives each gene's Prodigal protein ID -> which CDS in the GFF -> filter variants.
# ---------------------------------------------------------------------------
TARGETS = {
    'cysG':   'NP_462380.1',
    'menD':   'NP_461251.1',
    'ompF':   'NP_459974.1',
    'dcm':    'NP_460943.1',
    'yfeA':   'NP_461351.1',
    'ygbD':   'NP_461762.1',
    'STM4440':'NP_463301.1',
    'rimI':   'NP_463414.1',
    'sthE':   'NP_463447.1',
    'oadB':   'NP_462261.1',
    'ccmF':   'NP_461192.1',
}
print("\n=== Building gene-name <-> Prodigal CDS map via DIAMOND ===")

# Extract the 11 LT2 proteins into a query FASTA
query_faa = f"{WORKDIR}/lt2_targets.faa"
wanted = set(TARGETS.values())
written = set()
with open(LT2_FAA) as fin, open(query_faa, 'w') as fout:
    keep = False
    for line in fin:
        if line.startswith('>'):
            acc = line[1:].split()[0]
            keep = acc in wanted
            if keep: written.add(acc)
        if keep: fout.write(line)
print(f"  extracted {len(written)}/{len(wanted)} LT2 query proteins")

# DIAMOND against Prodigal proteins
db = f"{WORKDIR}/ncp_prot_db"
if not Path(f"{db}.dmnd").exists():
    subprocess.run(["diamond","makedb","--in",NCP_FAA,"-d",db],
                   check=True, capture_output=True)
m8 = f"{WORKDIR}/targets_vs_ncp.m8"
subprocess.run(["diamond","blastp","-q",query_faa,"-d",db,"-o",m8,
                "--outfmt","6","qseqid","sseqid","pident","length","evalue","bitscore",
                "-e","1e-20","-k","1","--quiet"], check=True)

# Best Prodigal hit per LT2 accession
lt2_to_prodigal = {}
with open(m8) as f:
    for line in f:
        q, s, pid, ln, ev, bs = line.split()
        if q not in lt2_to_prodigal or float(bs) > lt2_to_prodigal[q][1]:
            lt2_to_prodigal[q] = (s, float(bs), float(pid))

# Invert to find target -> Prodigal ID -> CDS coordinates
print("\n=== cysG and Table 1b gene look-up (via LT2 DIAMOND) ===")
for gene, lt2_acc in TARGETS.items():
    hit = lt2_to_prodigal.get(lt2_acc)
    if not hit:
        print(f"  {gene:10s} ({lt2_acc}): NO Prodigal hit")
        continue
    prodigal_id, bitscore, pident = hit
    # Prodigal IDs in GFF typically look like "1_1234"; strip any prefix if present
    cds_match = [c for c in cds if c['id'] == prodigal_id
                 or c['id'].endswith("_"+prodigal_id.split('_')[-1])
                 or prodigal_id.endswith(c['id'])]
    if not cds_match:
        print(f"  {gene:10s} ({lt2_acc}): Prodigal {prodigal_id} (pid {pident:.1f}%) — CDS not in GFF")
        continue
    c = cds_match[0]
    hits = [r for r in rows if c['start'] <= r['pos_ref'] <= c['end']]
    if hits:
        print(f"  {gene:10s} {prodigal_id}  CDS {c['start']}–{c['end']}  "
              f"({len(hits)} variant(s))")
        for h in hits:
            print(f"      pos {h['pos_ref']}: {h['ref_base']}->{h['qry_base']} ({h['type']})")
    else:
        print(f"  {gene:10s} {prodigal_id}  CDS {c['start']}–{c['end']}  no variant")

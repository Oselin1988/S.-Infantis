#!/usr/bin/env python3
"""Exact new peaks for the two cleavage-change mutations (dcm, STM4440)."""
import pandas as pd
from pathlib import Path

ROOT = Path("/mnt/data/salmonella_twin")
LT2_FAA = ROOT / "data/reference/lt2/ncbi/ncbi_dataset/data/GCF_000006945.2/protein.faa"
OUT = ROOT / "data/processed/module3a_maldi"

AA = {"G":57.021464,"A":71.037114,"S":87.032028,"P":97.052764,"V":99.068414,
      "T":101.047678,"C":103.009184,"L":113.084064,"I":113.084064,"N":114.042927,
      "D":115.026943,"Q":128.058578,"K":128.094963,"E":129.042593,"M":131.040485,
      "H":137.058912,"F":147.068414,"R":156.101111,"Y":163.063329,"W":186.079313}
H2O, PROTON = 18.010565, 1.007276
def mh(p):
    p = p.rstrip("*")
    return round(sum(AA[a] for a in p) + H2O + PROTON, 3) if p else None

def digest(seq):
    seq = seq.rstrip("*")
    sites = [i for i, aa in enumerate(seq[:-1]) if aa in "KR" and seq[i+1] != "P"]
    if seq[-1] in "KR": sites.append(len(seq)-1)
    out, start = [], 0
    for s in sites: out.append((start, s+1, seq[start:s+1])); start = s+1
    if start < len(seq): out.append((start, len(seq), seq[start:]))
    return out

seqs, name, buf = {}, None, []
for line in open(LT2_FAA):
    line = line.rstrip()
    if line.startswith(">"):
        if name: seqs[name] = "".join(buf)
        name = line[1:].split()[0]; buf = []
    else: buf.append(line)
if name: seqs[name] = "".join(buf)

CASES = {"dcm":{"pid":"NP_460943.1","pos":253,"mut":"R"},
         "STM4440":{"pid":"NP_463301.1","pos":22,"mut":"K"}}
WIN = (700.0, 4000.0)
rows = []
for gene, c in CASES.items():
    seq = seqs[c["pid"]]; p0 = c["pos"] - 1
    wt_set = {p for _,_,p in digest(seq)}
    mut_seq = seq[:p0] + c["mut"] + seq[p0+1:]
    mut_set = {p for _,_,p in digest(mut_seq)}
    lost, gained = wt_set - mut_set, mut_set - wt_set
    print(f"\n=== {gene} pos {c['pos']} -> {c['mut']} ===")
    for label, peps in [("LOST (WT only)", lost), ("GAINED (mutant only)", gained)]:
        print(f"  {label}:")
        for p in sorted(peps, key=len):
            m = mh(p)
            inw = "in-window" if (m and WIN[0] <= m <= WIN[1]) else "out-of-window"
            print(f"    {len(p):3d}aa  {m}  {inw}  {p[:15]}...")
            rows.append({"gene":gene,"change":label.split()[0].lower(),
                         "pep_len":len(p),"MH_Da":m,"in_pmf_window":inw})

pd.DataFrame(rows).to_csv(OUT / "module3a_cleavage_changes.csv", index=False)
print(f"\nSaved -> {OUT / 'module3a_cleavage_changes.csv'}")

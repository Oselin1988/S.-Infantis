#!/usr/bin/env python3
"""Module 3A v3 — tryptic peptide-mass-fingerprint extension.

For each of the 6 missense mutations in Table 1b, find every tryptic peptide
(0–2 missed cleavages) containing the mutation, compute WT and mutant [M+H]+,
and classify by whether the peptide is observable in the routine MALDI-TOF
PMF window (700-4000 Da).

Special case: mutations that create a new K/R (dcm G253R, STM4440 E22K)
change the tryptic cleavage pattern rather than producing a single Δmass.
"""
import pandas as pd
from pathlib import Path

ROOT    = Path("/mnt/data/salmonella_twin")
LT2_FAA = ROOT / "data/reference/lt2/ncbi/ncbi_dataset/data/GCF_000006945.2/protein.faa"
OUT     = ROOT / "data/processed/module3a_maldi"
OUT.mkdir(parents=True, exist_ok=True)

AA = {"G":57.021464,"A":71.037114,"S":87.032028,"P":97.052764,"V":99.068414,
      "T":101.047678,"C":103.009184,"L":113.084064,"I":113.084064,"N":114.042927,
      "D":115.026943,"Q":128.058578,"K":128.094963,"E":129.042593,"M":131.040485,
      "H":137.058912,"F":147.068414,"R":156.101111,"Y":163.063329,"W":186.079313}
H2O, PROTON = 18.010565, 1.007276

def mass_mh(seq):
    seq = seq.rstrip("*")
    if not seq: return None
    try: return round(sum(AA[a] for a in seq) + H2O + PROTON, 3)
    except KeyError: return None

def trypsin_digest(seq, missed=0):
    seq = seq.rstrip("*")
    sites = [i for i, aa in enumerate(seq[:-1]) if aa in "KR" and seq[i+1] != "P"]
    if seq and seq[-1] in "KR": sites.append(len(seq)-1)
    base, start = [], 0
    for s in sites:
        base.append((start, s+1, seq[start:s+1])); start = s+1
    if start < len(seq): base.append((start, len(seq), seq[start:]))
    full = base.copy()
    for k in range(1, missed+1):
        for i in range(len(base) - k):
            s = base[i][0]; e = base[i+k][1]
            full.append((s, e, seq[s:e]))
    return full

MUT = {
    "dcm":     {"pid":"NP_460943.1","pos":253,"wt":"G","mut":"R","creates_site":True},
    "yfeA":    {"pid":"NP_461351.1","pos":482,"wt":"S","mut":"F","creates_site":False},
    "ygbD":    {"pid":"NP_461762.1","pos":301,"wt":"G","mut":"D","creates_site":False},
    "cysG":    {"pid":"NP_462380.1","pos":303,"wt":"D","mut":"A","creates_site":False},
    "STM4440": {"pid":"NP_463301.1","pos":22, "wt":"E","mut":"K","creates_site":True},
    "rimI":    {"pid":"NP_463414.1","pos":131,"wt":"P","mut":"L","creates_site":False},
}

PMF_WIN = (700.0, 4000.0)

seqs, name, buf = {}, None, []
for line in open(LT2_FAA):
    line = line.rstrip()
    if line.startswith(">"):
        if name: seqs[name] = "".join(buf)
        name = line[1:].split()[0]; buf = []
    else: buf.append(line)
if name: seqs[name] = "".join(buf)

rows = []
for gene, m in MUT.items():
    seq = seqs.get(m["pid"])
    if not seq:
        print(f"[MISSING] {gene} {m['pid']}"); continue
    p0 = m["pos"] - 1
    if seq[p0] != m["wt"]:
        print(f"[MISMATCH] {gene}"); continue
    cands = [p for p in trypsin_digest(seq, missed=2) if p[0] <= p0 < p[1]]
    for s, e, p in cands:
        wt_mass = mass_mh(p)
        pi = p0 - s
        mut_pep = p[:pi] + m["mut"] + p[pi+1:]
        mut_mass = mass_mh(mut_pep)
        delta = round(mut_mass - wt_mass, 3) if (mut_mass and wt_mass) else None
        n_missed = sum(1 for i in range(len(p)-1) if p[i] in "KR" and p[i+1] != "P")
        if m["creates_site"]:
            feat = "cleavage_change"
        elif wt_mass is None:
            feat = "error"
        elif wt_mass < PMF_WIN[0]:
            feat = "pmf_too_small"
        elif wt_mass > PMF_WIN[1]:
            feat = "pmf_too_large"
        elif delta is not None and abs(delta) >= 0.5:
            feat = "pmf_peak_shift"
        else:
            feat = "pmf_silent"
        rows.append({"gene":gene,"protein_id":m["pid"],"mutation":f"{m['wt']}{m['pos']}{m['mut']}",
                     "peptide":p,"pep_len":len(p),"n_missed":n_missed,
                     "wt_pep_MH":wt_mass,"mut_pep_MH":mut_mass,"delta":delta,
                     "feature":feat,"note":""})

df = pd.DataFrame(rows)
df.to_csv(OUT / "module3a_pmf_features.csv", index=False)

print("\n=== All candidate peptides (0-2 missed cleavages) ===")
print(df[["gene","pep_len","n_missed","wt_pep_MH","mut_pep_MH","delta","feature"]].to_string(index=False))

print("\n=== Per-gene verdict (best in-window peptide, fewest missed cleavages) ===")
for gene in MUT:
    sub = df[df["gene"] == gene]
    if sub.empty: continue
    if MUT[gene]["creates_site"]:
        print(f"  {gene:8s} cleavage_change   (new {MUT[gene]['mut']} at {MUT[gene]['pos']})")
        continue
    in_win = sub[sub["feature"] == "pmf_peak_shift"].sort_values("n_missed")
    if not in_win.empty:
        b = in_win.iloc[0]
        print(f"  {gene:8s} pmf_peak_shift   pep {b.pep_len}aa  WT {b.wt_pep_MH} -> Mut {b.mut_pep_MH}  Δ={b.delta:+.3f}")
    else:
        classes = sub["feature"].value_counts().to_dict()
        print(f"  {gene:8s} NOT OBSERVABLE  {classes}")

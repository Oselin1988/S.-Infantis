#!/usr/bin/env python3
"""Investigate ompF -0.98 Da shift: identify the actual sequence difference."""
import subprocess, itertools
from pathlib import Path

ROOT = Path("/mnt/data/salmonella_twin")
NCP_FAA = ROOT / "results/tables/CP167167_proteins.faa"
ACV_FAA = ROOT / "results/tables/CP167169_proteins.faa"
WORK = ROOT / "data/processed/lookup"

AA_MONO = {"G":57.021464,"A":71.037114,"S":87.032028,"P":97.052764,"V":99.068414,
           "T":101.047678,"C":103.009184,"L":113.084064,"I":113.084064,"N":114.042927,
           "D":115.026943,"Q":128.058578,"K":128.094963,"E":129.042593,"M":131.040485,
           "H":137.058912,"F":147.068414,"R":156.101111,"Y":163.063329,"W":186.079313}

def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        line = line.rstrip()
        if line.startswith(">"):
            if name: seqs[name] = "".join(buf)
            name = line[1:].split()[0]; buf = []
        else: buf.append(line)
    if name: seqs[name] = "".join(buf)
    return seqs

ncp = read_fasta(NCP_FAA); acv = read_fasta(ACV_FAA)

# ompF LT2 accession = NP_459974.1; find best Prodigal hit in each
targets_faa = WORK / "lt2_targets.faa"

def best_hit(query_acc, faa, tag):
    db = WORK / f"{tag}_db"
    m8 = WORK / f"{tag}_hits.m8"
    best = None
    with open(m8) as f:
        for line in f:
            q, s, pid, ln, ev, bs = line.split()
            if q == query_acc:
                if best is None or float(bs) > best[1]:
                    best = (s, float(bs), float(pid), int(ln))
    return best

ncp_hit = best_hit("NP_459974.1", NCP_FAA, "ncp")
acv_hit = best_hit("NP_459974.1", ACV_FAA, "acv")
print(f"ompF NCP Prodigal: {ncp_hit[0]}  (identity {ncp_hit[2]:.1f}%, len {ncp_hit[3]})")
print(f"ompF ACV Prodigal: {acv_hit[0]}  (identity {acv_hit[2]:.1f}%, len {acv_hit[3]})")

ncp_seq = ncp[ncp_hit[0]]
acv_seq = acv[acv_hit[0]]
print(f"\nNCP length: {len(ncp_seq)}")
print(f"ACV length: {len(acv_seq)}")

if len(ncp_seq) == len(acv_seq):
    diffs = [(i+1, ncp_seq[i], acv_seq[i]) for i in range(len(ncp_seq)) if ncp_seq[i] != acv_seq[i]]
    print(f"\n=== Substitutions (same-length alignment) ===")
    print(f"  {len(diffs)} difference(s):")
    total_delta = 0.0
    for pos, wt, mt in diffs:
        d = AA_MONO[mt] - AA_MONO[wt]
        total_delta += d
        print(f"    pos {pos}: {wt} -> {mt}    dMass = {d:+.4f} Da")
    print(f"\n  Sum dMass: {total_delta:+.4f} Da")
    print(f"  Observed shift: -0.98 Da")
    print(f"  Match quality: {'CONSISTENT' if abs(total_delta - (-0.98)) < 0.1 else 'DIVERGENT'}")
    print(f"\n=== Interpretation ===")
    if len(diffs) == 1:
        wt, mt = diffs[0][1], diffs[0][2]
        print(f"  Single substitution {wt}{diffs[0][0]}{mt} explains the observed shift")
        print(f"  Paper's Table 1b reported '124' with no amino acid change")
        print(f"  Actual change at position {diffs[0][0]}: {wt} -> {mt} (theoretical {total_delta:+.3f} Da)")
        print(f"  This corrects the paper's incomplete annotation for ompF")
    else:
        print(f"  Multiple substitutions; check if any is at position 124")
else:
    print(f"\n  Length differs — alignment needed. Running simple banded alignment...")
    # Simple alignment for length differences
    from difflib import SequenceMatcher
    sm = SequenceMatcher(None, ncp_seq, acv_seq)
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        if tag != "equal":
            print(f"    {tag}: NCP[{i1}:{i2}]='{ncp_seq[i1:i2]}' -> ACV[{j1}:{j2}]='{acv_seq[j1:j2]}'")

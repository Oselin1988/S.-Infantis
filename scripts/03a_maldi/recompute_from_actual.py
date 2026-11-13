#!/usr/bin/env python3
"""Recompute intact + PMF masses from actual NCP/ACV Prodigal proteins.
Also builds the consolidated feature table the advisor requested."""
import subprocess
from pathlib import Path
import pandas as pd

ROOT = Path("/mnt/data/salmonella_twin")
NCP_FAA = ROOT / "results/tables/CP167167_proteins.faa"
ACV_FAA = ROOT / "results/tables/CP167169_proteins.faa"
LT2_FAA = ROOT / "data/reference/lt2/ncbi/ncbi_dataset/data/GCF_000006945.2/protein.faa"
OUT = ROOT / "data/processed/module3a_maldi"
WORKDIR = ROOT / "data/processed/lookup"
OUT.mkdir(parents=True, exist_ok=True); WORKDIR.mkdir(parents=True, exist_ok=True)

AA = {"G":57.021464,"A":71.037114,"S":87.032028,"P":97.052764,"V":99.068414,
      "T":101.047678,"C":103.009184,"L":113.084064,"I":113.084064,"N":114.042927,
      "D":115.026943,"Q":128.058578,"K":128.094963,"E":129.042593,"M":131.040485,
      "H":137.058912,"F":147.068414,"R":156.101111,"Y":163.063329,"W":186.079313}
H2O, PROTON = 18.010565, 1.007276

def mass(seq):
    seq = seq.rstrip("*")
    if not seq or any(a not in AA for a in seq): return None
    return round(sum(AA[a] for a in seq) + H2O + PROTON, 3)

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

def trypsin(seq):
    """Returns list of (start, end, peptide_seq, mass)."""
    seq = seq.rstrip("*")
    sites = [i for i,a in enumerate(seq[:-1]) if a in "KR" and seq[i+1] != "P"]
    if seq and seq[-1] in "KR": sites.append(len(seq)-1)
    out, start = [], 0
    for s in sites:
        pep = seq[start:s+1]
        out.append((start, s+1, pep, mass(pep)))
        start = s+1
    if start < len(seq):
        pep = seq[start:]
        out.append((start, len(seq), pep, mass(pep)))
    return out

# 11 LT2 target accessions and their gene names
TARGETS = {
    "NP_459974.1": "ompF",   "NP_460943.1": "dcm",    "NP_461251.1": "menD",
    "NP_461351.1": "yfeA",   "NP_461762.1": "ygbD",   "NP_462380.1": "cysG",
    "NP_463301.1": "STM4440","NP_463414.1": "rimI",   "NP_463447.1": "sthE",
    "NP_462261.1": "oadB",   "NP_461192.1": "ccmF",
}

# Extract the 11 LT2 targets into a query FASTA
targets_faa = WORKDIR / "lt2_targets.faa"
if not targets_faa.exists() or targets_faa.stat().st_size == 0:
    keep = False
    with open(targets_faa, "w") as out, open(LT2_FAA) as fin:
        for line in fin:
            if line.startswith(">"):
                acc = line[1:].split()[0]
                keep = acc in TARGETS
            if keep: out.write(line)
print(f"LT2 targets extracted: {targets_faa}")

def map_targets(query_faa, prodigal_faa, tag):
    """For each LT2 target, best Prodigal protein (by bitscore)."""
    db = WORKDIR / f"{tag}_db"
    if not Path(f"{db}.dmnd").exists():
        subprocess.run(["diamond","makedb","--in",str(prodigal_faa),"-d",str(db)],
                       check=True, capture_output=True)
    m8 = WORKDIR / f"{tag}_hits.m8"
    subprocess.run(["diamond","blastp","-q",str(query_faa),"-d",str(db),"-o",str(m8),
                    "--outfmt","6","qseqid","sseqid","pident","length","evalue","bitscore",
                    "-e","1e-5","-k","1","--quiet"], check=True)
    best = {}
    with open(m8) as f:
        for line in f:
            q, s, pid, ln, ev, bs = line.split()
            if q not in best or float(bs) > best[q][1]:
                best[q] = (s, float(bs), float(pid), int(ln))
    return best

print("\nMapping LT2 targets -> NCP and ACV Prodigal proteins...")
ncp_map = map_targets(targets_faa, NCP_FAA, "ncp")
acv_map = map_targets(targets_faa, ACV_FAA, "acv")

ncp_seqs = read_fasta(NCP_FAA)
acv_seqs = read_fasta(ACV_FAA)

print("\n=== Recomputed masses from actual NCP/ACV proteins ===\n")
rows = []
for lt2_acc, gene in TARGETS.items():
    ncp_hit, acv_hit = ncp_map.get(lt2_acc), acv_map.get(lt2_acc)
    if not ncp_hit:
        print(f"  [{gene}] NO NCP hit"); continue
    ncp_pid = ncp_hit[0]; acv_pid = acv_hit[0] if acv_hit else None
    ncp_seq = ncp_seqs.get(ncp_pid)
    acv_seq = acv_seqs.get(acv_pid) if acv_pid else None
    if not ncp_seq:
        print(f"  [{gene}] sequence missing"); continue

    ncp_m = mass(ncp_seq)
    acv_m = mass(acv_seq) if acv_seq else None
    delta = round(acv_m - ncp_m, 3) if (acv_m and ncp_m) else None

    # Classify
    if acv_seq is None:
        consequence = "ACV protein absent (truncation or unannotated)"
        feature = "intact_peak_loss"
    elif len(acv_seq) < len(ncp_seq) - 5:
        consequence = f"truncated ({len(ncp_seq)}->{len(acv_seq)} aa)"
        feature = "intact_peak_loss"
    elif delta is not None and abs(delta) < 0.5:
        consequence = "silent (no intact mass change)"
        feature = "abundance_only"
    else:
        consequence = f"peak shift {delta:+.2f} Da"
        feature = "peak_shift"

    # PMF
    pmf_feat = "n/a"
    pmf_ncp_pep = pmf_acv_pep = pmf_ncp_m = pmf_acv_m = pmf_delta = None
    if acv_seq is not None and ncp_seq:
        ncp_peps = trypsin(ncp_seq)
        acv_peps = trypsin(acv_seq)
        # Find peptides that differ: compare by start position
        ncp_by_start = {s: (e, p, m) for s, e, p, m in ncp_peps}
        acv_by_start = {s: (e, p, m) for s, e, p, m in acv_peps}
        for start in sorted(set(ncp_by_start) | set(acv_by_start)):
            n = ncp_by_start.get(start); a = acv_by_start.get(start)
            if n and a and n[1] != a[1]:
                # differing peptide at this position
                pmf_ncp_pep, pmf_acv_pep = n[1], a[1]
                pmf_ncp_m, pmf_acv_m = n[2], a[2]
                pmf_delta = round(a[2] - n[2], 3) if (a[2] and n[2]) else None
                # Classify: if same length but diff sequence, it's a shift; else pattern change
                if len(n[1]) == len(a[1]):
                    pmf_feat = "pmf_peak_shift" if abs(pmf_delta or 0) > 0.5 else "pmf_silent"
                else:
                    pmf_feat = "pmf_cleavage_change"
                break
        if pmf_feat == "n/a" and len(ncp_peps) != len(acv_peps):
            pmf_feat = "pmf_pattern_change"

    # Window checks
    intact_in_window = (ncp_m is not None) and (2000 <= ncp_m <= 20000)
    pmf_in_window = (pmf_ncp_m is not None) and (700 <= pmf_ncp_m <= 4000)

    rows.append({
        "gene": gene,
        "lt2_accession": lt2_acc,
        "ncp_prodigal_id": ncp_pid.split("|")[-1] if ncp_pid else "",
        "acv_prodigal_id": acv_pid.split("|")[-1] if acv_pid else "",
        "ncp_length": len(ncp_seq.rstrip("*")),
        "acv_length": len(acv_seq.rstrip("*")) if acv_seq else 0,
        "intact_mass_ncp": ncp_m,
        "intact_mass_acv": acv_m,
        "intact_delta": delta,
        "intact_consequence": consequence,
        "intact_feature": feature,
        "intact_in_window": intact_in_window,
        "pmf_ncp_peptide": pmf_ncp_pep,
        "pmf_acv_peptide": pmf_acv_pep,
        "pmf_mass_ncp": pmf_ncp_m,
        "pmf_mass_acv": pmf_acv_m,
        "pmf_delta": pmf_delta,
        "pmf_feature": pmf_feat,
        "pmf_in_window": pmf_in_window,
        "experimentally_observed": "not available (no NCP/ACV spectra)",
    })
    print(f"  {gene:10s} NCP {len(ncp_seq):4d}aa {ncp_m:>9.2f}  "
          f"ACV {(len(acv_seq) if acv_seq else 0):4d}aa {(acv_m if acv_m else 0):>9.2f}  "
          f"Δ={delta:+.2f}" if delta is not None else f"  {gene:10s} NCP {len(ncp_seq)} aa; ACV absent")
    if pmf_feat != "n/a":
        print(f"             PMF: {pmf_feat} ({pmf_ncp_m} -> {pmf_acv_m}, Δ={pmf_delta})")

df = pd.DataFrame(rows)
df.to_csv(OUT / "module3a_consolidated_feature_table.csv", index=False)
print(f"\n=== Consolidated feature table: {OUT/'module3a_consolidated_feature_table.csv'} ===")
print(f"  Rows: {len(df)}")
print(f"  Intact features:  {df['intact_feature'].value_counts().to_dict()}")
print(f"  PMF features:     {df['pmf_feature'].value_counts().to_dict()}")
print(f"  Intact in-window: {df['intact_in_window'].sum()}/{len(df)}")
print(f"  PMF in-window:    {df['pmf_in_window'].sum()}/{len(df)}")

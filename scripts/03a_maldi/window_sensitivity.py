#!/usr/bin/env python3
"""Window sensitivity under N-terminal processing alternatives.

Scenarios: (1) full-length predicted protein (current)
           (2) initiator Met removed (-131.04 Da)
           (3) Met removed + signal peptide predicted (SignalP is not
               installed; use a conservative 2 kDa approximation and flag it)
Checks whether any feature crosses the intact (2000-20000) or PMF
(700-4000) window boundary under scenarios 2 or 3.
"""
from pathlib import Path
import pandas as pd

ROOT = Path("/mnt/data/salmonella_twin")
TABLE = ROOT / "data/processed/module3a_maldi/module3a_consolidated_feature_table.csv"
NCP_FAA = ROOT / "results/tables/CP167167_proteins.faa"
ACV_FAA = ROOT / "results/tables/CP167169_proteins.faa"
OUT = ROOT / "data/processed/module3a_maldi/window_sensitivity.csv"

# Met residue as it appears in a peptide chain minus water contribution
MET_MASS = 131.040485 - 0.0  # full Met contribution; removing it subtracts 131.04 from [M+H]+
SIGNAL_PEPTIDE_APPROX = 2000.0   # conservative approximation for signal-peptide-possessing proteins
INTACT_WINDOW = (2000.0, 20000.0)
PMF_WINDOW    = (700.0, 4000.0)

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

df = pd.read_csv(TABLE)

print(f"=== Window sensitivity: intact features (2,000-20,000 Da) ===\n")
print(f"{'gene':10s} {'full':>10s} {'-Met':>10s} {'-Met-SP':>10s}  {'full_in':>8s} {'Met_in':>8s} {'SP_in':>8s}  changed?")
rows = []
for _, r in df.iterrows():
    ncp = r["intact_mass_ncp"]
    acv = r["intact_mass_acv"]
    if pd.isna(ncp):
        print(f"  {r['gene']:10s} (no intact mass — ACV protein absent or unmatched)")
        continue
    full_in = INTACT_WINDOW[0] <= ncp <= INTACT_WINDOW[1]
    met_in  = INTACT_WINDOW[0] <= (ncp - MET_MASS) <= INTACT_WINDOW[1]
    sp_in   = INTACT_WINDOW[0] <= (ncp - MET_MASS - SIGNAL_PEPTIDE_APPROX) <= INTACT_WINDOW[1]
    changed = "FLIP" if (full_in != sp_in) else ""
    print(f"  {r['gene']:10s} {ncp:>10.1f} {ncp-MET_MASS:>10.1f} {ncp-MET_MASS-SIGNAL_PEPTIDE_APPROX:>10.1f}  "
          f"{str(full_in):>8s} {str(met_in):>8s} {str(sp_in):>8s}  {changed}")
    rows.append({"feature_type": "intact", "gene": r["gene"], "mass_full": ncp,
                 "mass_minus_Met": round(ncp-MET_MASS,3),
                 "mass_minus_Met_SP": round(ncp-MET_MASS-SIGNAL_PEPTIDE_APPROX,3),
                 "full_in_window": full_in, "Met_in_window": met_in,
                 "SP_in_window": sp_in, "flipped": changed != ""})

print(f"\n=== Window sensitivity: PMF peptide features (700-4,000 Da) ===\n")
print(f"{'gene':10s} {'pep_mass':>10s}  {'in_window':>10s}  note")
for _, r in df.iterrows():
    pm = r["pmf_mass_ncp"]
    if pd.isna(pm):
        continue
    in_w = PMF_WINDOW[0] <= pm <= PMF_WINDOW[1]
    note = ""
    if not in_w and pm > PMF_WINDOW[1]:
        note = f"{pm - PMF_WINDOW[1]:.1f} Da above upper boundary"
    elif not in_w and pm < PMF_WINDOW[0]:
        note = f"{PMF_WINDOW[0] - pm:.1f} Da below lower boundary"
    print(f"  {r['gene']:10s} {pm:>10.1f}  {str(in_w):>10s}  {note}")
    rows.append({"feature_type": "pmf", "gene": r["gene"], "mass_full": pm,
                 "mass_minus_Met": None, "mass_minus_Met_SP": None,
                 "full_in_window": in_w, "Met_in_window": None,
                 "SP_in_window": None, "flipped": False})

pd.DataFrame(rows).to_csv(OUT, index=False)
print(f"\nSaved: {OUT}")
print("\n=== Summary ===")
flipped = [r for r in rows if r.get("flipped")]
print(f"  Features that flip window membership under processing: {len(flipped)}")
for f in flipped:
    print(f"    {f['feature_type']}/{f['gene']}")

print(f"\n=== Required relabeling ===")
print(f"  ompF peptide at {df[df['gene']=='ompF']['pmf_mass_ncp'].iloc[0]:.1f} Da is a PEPTIDE mass,")
print(f"  not an intact-protein mass. It sits {df[df['gene']=='ompF']['pmf_mass_ncp'].iloc[0]-4000:.1f} Da")
print(f"  above the PMF window; classified 'out_of_window', not 'abundance'.")

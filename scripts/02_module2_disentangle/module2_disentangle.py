#!/usr/bin/env python3
"""Module 2: Disentangled identity–state representation and diagnostic
vulnerability simulation for Salmonella Infantis NCP/ACV.

Inputs : data/processed/module1_omics/gene_level_state_table.csv
Outputs: data/processed/module2_latent/*
"""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import chi2_contingency, fisher_exact

ROOT = Path("/mnt/data/salmonella_twin")
IN   = ROOT / "data/processed/module1_omics/gene_level_state_table.csv"
OUT  = ROOT / "data/processed/module2_latent"
OUT.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(IN)

# ---------------------------------------------------------------------------
# Patch coupled genes: mutation + expression both present.
# From the paper's Discussion text (not Table 1b):
#   cysG: transcript up, protein down
#   ompF: transcript down, protein down
#   sthE: transcript down (protein not reported)
# ---------------------------------------------------------------------------
patch = {
    "cysG": {"transcript_dir": "up",   "protein_dir": "down"},
    "ompF": {"transcript_dir": "down", "protein_dir": "down"},
    "sthE": {"transcript_dir": "down", "protein_dir": ""},
}
for gene, cols in patch.items():
    idx = df.index[df["gene"] == gene]
    for col, val in cols.items():
        if val:
            df.loc[idx, col] = val

# ---------------------------------------------------------------------------
# Feature vectors
# ---------------------------------------------------------------------------
mutation     = (df["mutation_type"].fillna("") != "").astype(int).values
transcript   = df["transcript_dir"].fillna("").map({"up": 1, "down": -1, "": 0}).astype(int).values
protein      = df["protein_dir"].fillna("").map({"up": 1, "down": -1, "": 0}).astype(int).values
expression   = np.sign(transcript + protein)  # combined direction

has_mut = mutation == 1
has_exp = expression != 0
cat = np.where(has_mut & has_exp, "coupled",
      np.where(has_mut, "mutation_only",
      np.where(has_exp, "expression_only", "neither")))

print(f"Total genes: {len(df)}")
for c in ["mutation_only", "expression_only", "coupled", "neither"]:
    print(f"  {c:18s}: {(cat == c).sum()}")

# ---------------------------------------------------------------------------
# Falsification test 1: are mutation and expression independent?
# ---------------------------------------------------------------------------
table = pd.crosstab(has_mut, has_exp)
print("\nContingency (rows = has_mutation, cols = has_expression):")
print(table)

try:
    chi2, p, _, _ = chi2_contingency(table, correction=False)
    test_name = "chi-square"
except ValueError:
    # Fallback if expected counts are too small
    _, p = fisher_exact(table.values)
    chi2 = float("nan")
    test_name = "Fisher exact"

print(f"\nIndependence test ({test_name}): p = {p:.4f}")
if p < 0.05:
    print("  → mutation and expression are COUPLED (partial entanglement)")
else:
    print("  → mutation and expression are INDEPENDENT (disentanglement supported)")

# ---------------------------------------------------------------------------
# Falsification test 2: diagnostic vulnerability simulation
# Revert N expression genes (randomly chosen, seeded) toward NCP state.
# Track state signal and mutation signal as N increases.
# ---------------------------------------------------------------------------
original_state_signal = int(np.abs(expression).sum())
identity_signal       = int(mutation.sum())

np.random.seed(42)
exp_idx = np.where(has_exp)[0]
revert_order = np.random.permutation(exp_idx)

n_steps = len(exp_idx) + 1
rows = []
for n in range(n_steps):
    reverted = np.zeros_like(expression)
    reverted[revert_order[:n]] = 1
    state_sig = int(np.abs(expression * (1 - reverted)).sum())
    rows.append({
        "n_reverted": n,
        "frac_reverted": round(n / max(len(exp_idx), 1), 3),
        "state_signal": state_sig,
        "identity_signal": identity_signal,
        "state_detector_confidence": round(state_sig / original_state_signal, 3),
    })

curve = pd.DataFrame(rows)

# Escape point: smallest N where state signal drops below 50% of original
threshold = 0.5 * original_state_signal
escape_n = int(curve.loc[curve["state_signal"] < threshold, "n_reverted"].min()) \
           if (curve["state_signal"] < threshold).any() else None
escape_pct = round(100 * escape_n / len(exp_idx), 1) if escape_n is not None else None

print(f"\nDiagnostic vulnerability simulation:")
print(f"  original state signal : {original_state_signal}")
print(f"  identity signal       : {identity_signal} (unchanged by reversion)")
print(f"  escape point          : revert {escape_n}/{len(exp_idx)} expression genes "
      f"({escape_pct}%) for state detector to fall below 50%")
print(f"  at escape point       : state detector confidence <50%, identity detector still 100%")

# ---------------------------------------------------------------------------
# Pathway crosstab
# ---------------------------------------------------------------------------
pathway_tab = pd.crosstab(df["pathway"], cat)
print("\nPathway × category:")
print(pathway_tab)

# ---------------------------------------------------------------------------
# Save
# ---------------------------------------------------------------------------
df["category"]         = cat
df["expression_score"] = expression
df["mutation_score"]   = mutation
df.to_csv(OUT / "module2_gene_categories.csv", index=False)
pathway_tab.to_csv(OUT / "module2_pathway_crosstab.csv")
curve.to_csv(OUT / "module2_vulnerability_curve.csv", index=False)

summary = OUT / "module2_summary.txt"
with summary.open("w") as f:
    f.write(f"Module 2 — Disentangled identity-state summary\n")
    f.write(f"=============================================\n\n")
    f.write(f"Input: {IN}\n")
    f.write(f"Total genes: {len(df)}\n")
    for c in ["mutation_only", "expression_only", "coupled", "neither"]:
        f.write(f"  {c:18s}: {(cat == c).sum()}\n")
    f.write(f"\nIndependence test ({test_name}): p = {p:.4f}\n")
    f.write(f"  interpretation: {'COUPLED' if p < 0.05 else 'INDEPENDENT'}\n")
    f.write(f"\nVulnerability simulation:\n")
    f.write(f"  original state signal : {original_state_signal}\n")
    f.write(f"  identity signal       : {identity_signal}\n")
    f.write(f"  escape point          : revert {escape_n}/{len(exp_idx)} genes "
            f"({escape_pct}%)\n")
    f.write(f"  → at escape point, state detector <50% confidence, "
            f"identity detector retains 100%\n")

print(f"\nSaved:")
for fp in [OUT / "module2_gene_categories.csv",
           OUT / "module2_pathway_crosstab.csv",
           OUT / "module2_vulnerability_curve.csv",
           OUT / "module2_summary.txt"]:
    print(f"  {fp}")

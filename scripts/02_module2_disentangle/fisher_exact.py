#!/usr/bin/env python3
"""Report both chi-square and Fisher exact for the 2x2 contingency table,
plus expected cell counts and explicit test assumptions."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, fisher_exact

ROOT = Path(__file__).resolve().parents[2]
IN = ROOT / "data/processed/module2_latent/module2_gene_categories.csv"
OUT = ROOT / "data/processed/module2_latent"

df = pd.read_csv(IN)
has_mut = (df["category"] != "expression_only").astype(int).values
has_exp = (df["category"] != "mutation_only").astype(int).values

# 2x2: rows = has_mutation, cols = has_expression
table = np.array([[int(((has_mut==0)&(has_exp==0)).sum()), int(((has_mut==0)&(has_exp==1)).sum())],
                  [int(((has_mut==1)&(has_exp==0)).sum()), int(((has_mut==1)&(has_exp==1)).sum())]])
print(f"Contingency table (rows = has_mutation, cols = has_expression):")
print(f"  [ {table[0,0]:3d}  {table[0,1]:3d} ]")
print(f"  [ {table[1,0]:3d}  {table[1,1]:3d} ]")

chi2, p_chi, dof, expected = chi2_contingency(table, correction=False)
_, p_fisher = fisher_exact(table)

print(f"\n=== Chi-square (no continuity correction) ===")
print(f"  chi2 = {chi2:.4f}, df = {dof}, p = {p_chi:.6f}")
print(f"  Expected counts:")
print(f"    [ {expected[0,0]:6.2f}  {expected[0,1]:6.2f} ]")
print(f"    [ {expected[1,0]:6.2f}  {expected[1,1]:6.2f} ]")
print(f"  Cells < 5: {(expected < 5).sum()}/4  (min = {expected.min():.2f})")
if expected.min() < 5:
    print(f"  → chi-square approximation is unreliable; Fisher exact is primary")

print(f"\n=== Fisher exact test ===")
print(f"  p = {p_fisher:.6f}")
print(f"  → {'Significant' if p_fisher < 0.05 else 'Not significant'} at α=0.05")

# Report both to a small file
summary = OUT / "module2_statistical_tests.txt"
with summary.open("w") as f:
    f.write(f"Contingency table:\n  [[{table[0,0]}, {table[0,1]}],\n   [{table[1,0]}, {table[1,1]}]]\n\n")
    f.write(f"Chi-square: chi2={chi2:.4f}, df={dof}, p={p_chi:.6g}\n")
    f.write(f"Fisher exact: p={p_fisher:.6g}\n")
    f.write(f"Min expected count: {expected.min():.2f}\n")
    f.write(f"Primary test (expected < 5): Fisher exact\n")
print(f"\nSaved: {summary}")

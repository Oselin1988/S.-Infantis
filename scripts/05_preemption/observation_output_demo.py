#!/usr/bin/env python3
"""Demonstrate that an incoming observation batch changes the twin's output:
   prior panel ranking -> observed -> posterior panel ranking."""
import numpy as np, pandas as pd
from pathlib import Path
from collections import OrderedDict

ROOT = Path("/mnt/data/salmonella_twin")
OUT = ROOT / "data/processed/module5_preemption"

# True detection probabilities (from Module 5, PMF mode)
TRUE_P = {
    "dcm": 1.00, "yfeA": 1.00, "ygbD": 1.00, "cysG": 1.00, "STM4440": 1.00,
    "rimI": 1.00, "menD": 1.00, "sthE": 1.00, "oadB": 1.00, "ccmF": 1.00,
    "ompF": 0.00,
}

rng = np.random.default_rng(42)
N_SPECTRA = 10

# Diffuse prior: Beta(1,1) for all genes
prior_alpha = {g: 1.0 for g in TRUE_P}
prior_beta = {g: 1.0 for g in TRUE_P}
prior_mean = {g: prior_alpha[g] / (prior_alpha[g] + prior_beta[g]) for g in TRUE_P}
prior_panel = sorted(TRUE_P, key=lambda g: -prior_mean[g])[:3]

print("=== Prior (no observations) ===")
print(f"  Diffuse prior Beta(1,1) for all genes")
print(f"  Panel (top-3 by posterior mean): {prior_panel}")
print(f"  Expected coverage: {sum(prior_mean.values()):.2f}/11")

# Simulate 10 spectra: for each gene, count detections
detections = {g: 0 for g in TRUE_P}
for _ in range(N_SPECTRA):
    for g, p in TRUE_P.items():
        detections[g] += int(rng.binomial(1, p))

# Posterior update
post_alpha = {g: 1.0 + detections[g] for g in TRUE_P}
post_beta = {g: 1.0 + (N_SPECTRA - detections[g]) for g in TRUE_P}
post_mean = {g: post_alpha[g] / (post_alpha[g] + post_beta[g]) for g in TRUE_P}
post_panel = sorted(TRUE_P, key=lambda g: -post_mean[g])[:3]

print(f"\n=== After {N_SPECTRA} spectra observed ===")
print(f"  Observations per gene (detections/total):")
for g in sorted(TRUE_P):
    print(f"    {g:10s} {detections[g]:2d}/{N_SPECTRA}  posterior={post_mean[g]:.3f}  (true={TRUE_P[g]:.2f})")

print(f"\n  Expected coverage: {sum(post_mean.values()):.2f}/11  (true={sum(TRUE_P.values()):.2f})")
print(f"\n=== Panel recommendation change ===")
print(f"  Prior panel:     {prior_panel}   marginal={sum(prior_mean[g] for g in prior_panel):.2f}")
print(f"  Posterior panel: {post_panel}   marginal={sum(post_mean[g] for g in post_panel):.2f}")
if prior_panel != post_panel:
    print(f"  → PANEL CHANGED: observations drove the twin's recommendation")
else:
    print(f"  → Panel unchanged: prior was already at ceiling")

# Write to CSV
df = pd.DataFrame([{"gene": g, "true_p": TRUE_P[g], "detections": detections[g],
                     "prior_mean": prior_mean[g], "posterior_mean": post_mean[g],
                     "alpha": post_alpha[g], "beta": post_beta[g]} for g in TRUE_P])
df.to_csv(OUT / "observation_output_demo.csv", index=False)
print(f"\nSaved: {OUT/'observation_output_demo.csv'}")

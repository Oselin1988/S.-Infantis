#!/usr/bin/env python3
"""Observation->output demo v2: non-degenerate true_p so the panel can change.
Realistic PMF detection probabilities, differentiated by peptide quality:
 - 4 clean peak shifts (yfeA, ygbD, cysG, rimI): high detectability
 - 2 cleavage changes (dcm, STM4440): pattern change, medium-high
 - 3 truncations (menD, sthE, ccmF): pattern change, lower (unquantified)
 - oadB: not recovered at protein level -> 0.10 (mostly miss)
 - ompF: out-of-window -> 0.00
"""
import numpy as np, pandas as pd
from pathlib import Path

OUT = Path("/mnt/data/salmonella_twin/data/processed/module5_preemption")
OUT.mkdir(parents=True, exist_ok=True)

TRUE_P = {
    "yfeA": 0.95, "ygbD": 0.95, "cysG": 0.92, "rimI": 0.90,   # clean peak shifts
    "dcm": 0.80,  "STM4440": 0.75,                              # cleavage changes
    "menD": 0.55, "sthE": 0.50, "ccmF": 0.60,                   # truncations (pattern)
    "oadB": 0.10, "ompF": 0.00,                                 # unconfirmed / out-of-window
}

rng = np.random.default_rng(42)
N_SPECTRA = 10

def update(det, n):
    a = {g: 1 + det[g] for g in det}
    b = {g: 1 + (n - det[g]) for g in det}
    return {g: a[g]/(a[g]+b[g]) for g in det}

prior = {g: 0.5 for g in TRUE_P}
prior_panel = sorted(TRUE_P, key=lambda g: -prior[g])[:3]

det = {g: 0 for g in TRUE_P}
for _ in range(N_SPECTRA):
    for g, p in TRUE_P.items():
        det[g] += int(rng.binomial(1, p))

post = update(det, N_SPECTRA)
post_panel = sorted(TRUE_P, key=lambda g: -post[g])[:3]

print("=== Prior (diffuse Beta(1,1), no observations) ===")
print(f"  Every gene at p=0.50; top-3 panel = {prior_panel} (alphabetical tie)")
print(f"  Expected coverage: {sum(prior.values()):.2f}/11")

print(f"\n=== After {N_SPECTRA} spectra ===")
for g in sorted(TRUE_P, key=lambda x: -post[x]):
    print(f"  {g:10s} {det[g]:2d}/{N_SPECTRA}  post={post[g]:.3f}  true={TRUE_P[g]:.2f}")
print(f"\n  Expected coverage: {sum(post.values()):.2f}/11  (true={sum(TRUE_P.values()):.2f})")

print(f"\n=== Panel recommendation ===")
print(f"  Prior:     {prior_panel}   marginal={sum(prior[g] for g in prior_panel):.2f}")
print(f"  Posterior: {post_panel}   marginal={sum(post[g] for g in post_panel):.2f}")
if prior_panel != post_panel:
    print(f"  → PANEL CHANGED — observations drove the twin's recommendation")
else:
    print(f"  → panel unchanged")

pd.DataFrame([{"gene": g, "true_p": TRUE_P[g], "detections": det[g],
               "posterior_mean": post[g]} for g in TRUE_P]) \
  .to_csv(OUT / "observation_output_demo_v2.csv", index=False)

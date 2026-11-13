#!/usr/bin/env python3
"""Module 5 — Pre-emptive panel design and dynamic-update contract.

Upgrades Module 4's binary resolvability to a probabilistic detector:
  P_detect = Phi( (|delta| - FWHM) / sigma_mass )
where sigma_mass = m * sigma_ppm * 1e-6 and FWHM = m/R.

HONESTY STATEMENT
All measurements in Section 5D are SIMULATED Bernoulli draws from the
model's own P_detect. The calibration reported is a self-consistency check
of the update rule, NOT biological validation.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import norm

ROOT = Path("/mnt/data/salmonella_twin")
OUT  = ROOT / "data/processed/module5_preemption"
OUT.mkdir(parents=True, exist_ok=True)
np.random.seed(42)

DETECTORS = {
    "Bruker_linear_R1500_500ppm": {"R": 1500,  "sigma_ppm": 500, "window": (2000, 20000), "mode": "intact"},
    "VITEK_linear_R2000_400ppm":  {"R": 2000,  "sigma_ppm": 400, "window": (2000, 20000), "mode": "intact"},
    "Bruker_refl_R12000_100ppm":  {"R": 12000, "sigma_ppm": 100, "window": (700, 4000),   "mode": "pmf"},
    "Generic_refl_R8000_200ppm":  {"R": 8000,  "sigma_ppm": 200, "window": (700, 4000),   "mode": "pmf"},
}

# Per-gene best feature per modality
# types: peak_shift / cleavage_change / wt_peak_loss / pattern_change / abundance
FEATURES = {
    "dcm":     {"intact":{"type":"peak_shift","wt":54103.618,"delta":99.079},
                "pmf":   {"type":"cleavage_change","wt":1231.671,"delta":None}},
    "yfeA":    {"intact":{"type":"peak_shift","wt":83143.018,"delta":60.036},
                "pmf":   {"type":"peak_shift","wt":1874.982,"delta":60.036}},
    "ygbD":    {"intact":{"type":"peak_shift","wt":41147.490,"delta":58.005},
                "pmf":   {"type":"peak_shift","wt":996.584,"delta":58.005}},
    "cysG":    {"intact":{"type":"peak_shift","wt":50116.177,"delta":-43.990},
                "pmf":   {"type":"peak_shift","wt":965.484,"delta":-43.990}},
    "STM4440": {"intact":{"type":"peak_shift","wt":12312.246,"delta":-0.948},
                "pmf":   {"type":"cleavage_change","wt":1298.743,"delta":None}},
    "rimI":    {"intact":{"type":"peak_shift","wt":16677.504,"delta":16.031},
                "pmf":   {"type":"peak_shift","wt":2335.110,"delta":16.031}},
    "ompF":    {"intact":{"type":"abundance","wt":40024.129,"delta":None},
                "pmf":   None},
    "menD":    {"intact":{"type":"wt_peak_loss","wt":61486.047,"delta":None},
                "pmf":   {"type":"pattern_change","wt":None,"delta":None}},
    "sthE":    {"intact":{"type":"wt_peak_loss","wt":37452.285,"delta":None},
                "pmf":   {"type":"pattern_change","wt":None,"delta":None}},
    "oadB":    {"intact":{"type":"wt_peak_loss","wt":44894.665,"delta":None},
                "pmf":   {"type":"pattern_change","wt":None,"delta":None}},
    "ccmF":    {"intact":{"type":"wt_peak_loss","wt":70338.247,"delta":None},
                "pmf":   {"type":"pattern_change","wt":None,"delta":None}},
}

def p_detect(feat, d):
    if feat is None: return 0.0
    lo, hi = d["window"]; t = feat["type"]
    if t == "pattern_change": return 1.0
    if t == "abundance":      return 0.0
    wt = feat["wt"]
    if wt is None or not (lo <= wt <= hi): return 0.0
    if t in ("wt_peak_loss","cleavage_change"): return 1.0
    if t == "peak_shift":
        delta = feat["delta"]
        if delta is None: return 0.0
        fwhm = wt / d["R"]; sigma_da = wt * d["sigma_ppm"] * 1e-6
        if sigma_da <= 0: return 0.0
        return float(norm.cdf((abs(delta) - fwhm) / sigma_da))
    return 0.0

# ---------- 5A / 5B : per-gene P_detect and coverage ----------
print("="*78); print("Module 5A/5B — Probabilistic per-gene detection probability"); print("="*78)
genes = list(FEATURES.keys()); records = []
for dname, d in DETECTORS.items():
    pvals = {g: p_detect(FEATURES[g].get(d["mode"]), d) for g in genes}
    exp_cov = sum(pvals.values()); hard = sum(1 for v in pvals.values() if v > 0.5)
    print(f"\n{dname}  (mode={d['mode']}, R={d['R']}, sigma={d['sigma_ppm']} ppm)")
    print(f"  expected coverage = {exp_cov:5.2f}/11   hard coverage (P>0.5) = {hard:2d}/11")
    for g in genes:
        print(f"    {g:10s}  P = {pvals[g]:.4f}")
        records.append({"detector":dname,"mode":d["mode"],"gene":g,"P_detect":pvals[g]})
pd.DataFrame(records).to_csv(OUT/"module5_pdetect.csv", index=False)

# ---------- 5C : pre-emptive panel design ----------
print("\n"+"="*78); print("Module 5C — Pre-emptive panel design"); print("="*78)
int_det = DETECTORS["Bruker_linear_R1500_500ppm"]
pmf_det = DETECTORS["Bruker_refl_R12000_100ppm"]
int_p = {g: p_detect(FEATURES[g].get("intact"), int_det) for g in genes}
pmf_p = {g: p_detect(FEATURES[g].get("pmf"),    pmf_det) for g in genes}

for mod, pvals, dname in [("intact", int_p, "Bruker_linear_R1500_500ppm"),
                           ("pmf",    pmf_p, "Bruker_refl_R12000_100ppm")]:
    print(f"\n{mod.upper()} ({dname}):")
    ranked = sorted(pvals.items(), key=lambda x: -x[1])
    for K in [1,3,5,8,11]:
        top = ranked[:K]; print(f"  K={K:2d}  marginal={sum(p for _,p in top):.2f}  panel={[g for g,_ in top]}")
    pd.DataFrame(ranked, columns=["gene","P_detect"]).to_csv(OUT/f"module5_panel_{mod}.csv", index=False)

# ---------- 5D : dynamic update contract ----------
print("\n"+"="*78); print("Module 5D — Dynamic update contract (Beta-Bernoulli)"); print("="*78)
print("NOTE: 'measurements' are SIMULATED Bernoulli draws from the model's own P_detect.")
print("      This is a self-consistency check of the update rule, not biological validation.\n")

true_p = pmf_p; n_waves, per_wave = 4, 5
posterior = {g: [] for g in genes}
for g in genes:
    a, b = 1.0, 1.0
    for w in range(n_waves):
        for _ in range(per_wave):
            obs = np.random.binomial(1, true_p[g]); a += obs; b += (1-obs)
        posterior[g].append(a / (a + b))

true_cov = sum(true_p.values())
print(f"  {'wave':5s}  {'est_cov':>8s}  {'true_cov':>8s}  {'error':>8s}")
for w in range(n_waves):
    est = sum(posterior[g][w] for g in genes)
    print(f"  {w+1:<5d}  {est:8.2f}  {true_cov:8.2f}  {abs(est-true_cov):8.2f}")

brier = []
for g in genes:
    a, b = 1.0, 1.0
    train = [np.random.binomial(1, true_p[g]) for _ in range(10)]
    held  = [np.random.binomial(1, true_p[g]) for _ in range(10)]
    for o in train: a += o; b += (1-o)
    brier.append((a/(a+b) - np.mean(held))**2)
print(f"\n  Held-out Brier (posterior vs held-out frequency): {np.mean(brier):.4f}")

pd.DataFrame({g: posterior[g] for g in genes}).to_csv(OUT/"module5_posterior_trajectories.csv", index=False)
print(f"\nSaved -> {OUT}")

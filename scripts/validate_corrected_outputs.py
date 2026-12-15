#!/usr/bin/env python3
"""Fail-fast consistency checks for corrected NCP/ACV outputs and figures."""
from pathlib import Path
import sys
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data/processed"
EXPECTED_PMF = {"dcm", "menD", "yfeA", "ygbD", "cysG", "STM4440", "rimI", "sthE", "ccmF"}
EXPECTED_GENES = {"ompF", "dcm", "menD", "yfeA", "ygbD", "cysG", "STM4440", "rimI", "sthE", "oadB", "ccmF"}
errors = []


def load(path):
    if not path.is_file():
        errors.append(f"MISSING: {path.relative_to(ROOT)}")
        return None
    return pd.read_csv(path)

# Module 2 checks
cats = load(DATA / "module2_latent/module2_gene_categories.csv")
vuln = load(DATA / "module2_latent/module2_vulnerability_curve.csv")
sensitivity = load(
    DATA / "module2_latent/module2_vulnerability_sensitivity.csv"
)

if cats is not None:
    if len(cats) != 51:
        errors.append(
            f"Module 2 gene table should contain 51 genes, found {len(cats)}"
        )

    got = cats.category.value_counts().to_dict()
    expected = {
        "mutation_only": 9,
        "expression_only": 40,
        "coupled": 2,
    }

    for label, n in expected.items():
        if got.get(label, 0) != n:
            errors.append(
                f"Module 2 category {label}: expected {n}, "
                f"found {got.get(label, 0)}"
            )

    if got.get("neither", 0) != 0:
        errors.append(
            f"Module 2 neither category should be 0, found {got.get('neither', 0)}"
        )

if vuln is not None:
    retention_col = "normalized_state_signal_retention"

    if retention_col not in vuln.columns:
        errors.append(
            "Module 2 baseline curve is missing normalized state-signal retention"
        )
    else:
        if "state_detector_confidence" in vuln.columns:
            errors.append(
                "Legacy state_detector_confidence column remains in Module 2 output"
            )

        if len(vuln) != 43:
            errors.append(
                f"Baseline vulnerability curve should contain 43 rows, found {len(vuln)}"
            )

        at_half = vuln.loc[
            np.isclose(vuln[retention_col], 0.5),
            "n_reverted"
        ]
        below = vuln.loc[
            vuln[retention_col] < 0.5,
            "n_reverted"
        ]

        if at_half.empty or int(at_half.iloc[0]) != 21:
            errors.append(
                "Baseline state-signal retention should equal 50% at 21/42 reversions"
            )

        if below.empty or int(below.iloc[0]) != 22:
            errors.append(
                "Baseline state-signal retention should first fall below 50% "
                "at 22/42 reversions"
            )

if sensitivity is not None:
    retention_col = "normalized_state_signal_retention"

    if retention_col not in sensitivity.columns:
        errors.append(
            "Module 2 cysG sensitivity curve is missing normalized state-signal retention"
        )
    else:
        if len(sensitivity) != 44:
            errors.append(
                f"cysG sensitivity curve should contain 44 rows, found {len(sensitivity)}"
            )

        before = sensitivity.loc[
            sensitivity["n_reverted"] == 21, retention_col
        ]
        below = sensitivity.loc[
            sensitivity["n_reverted"] == 22, retention_col
        ]

        if before.empty or not np.isclose(float(before.iloc[0]), 22/43):
            errors.append(
                "cysG sensitivity retention at 21/43 reversions should equal 22/43"
            )

        if below.empty or not np.isclose(float(below.iloc[0]), 21/43):
            errors.append(
                "cysG sensitivity retention at 22/43 reversions should equal 21/43"
            )

# Module 3A complete-digest checks
feature = load(DATA / "module3a_maldi/module3a_consolidated_feature_table.csv")
if feature is not None:
    if len(feature) != 11 or set(feature.gene) != EXPECTED_GENES:
        errors.append("Module 3A consolidated table must contain exactly the 11 identity genes")
    if "pmf_in_window" in feature.columns:
        eligible = set(feature.loc[feature.pmf_in_window.astype(bool), "gene"])
        if eligible != EXPECTED_PMF:
            errors.append(f"PMF eligible gene set mismatch. Expected {sorted(EXPECTED_PMF)}, got {sorted(eligible)}")
    else:
        errors.append("Module 3A table lacks pmf_in_window")
    oad = feature.loc[feature.gene == "oadB"]
    if not oad.empty and oad.iloc[0].intact_feature != "no_protein_sequence_difference":
        errors.append("oadB should remain explicitly identified as no predicted protein-sequence difference")

# Module 4 all-11 denominator checks
coverage = load(DATA / "module4_vulnerability/module4_detector_coverage.csv")
pdet = load(DATA / "module4_vulnerability/module4_pdetect.csv")
if coverage is not None:
    if not (coverage.denominator == 11).all():
        errors.append("Module 4 detector coverage denominator must be 11 for every detector")
    pmf_cov = coverage[coverage["mode"] == "pmf"]
    if not (pmf_cov.covered == 9).all():
        errors.append("Module 4 PMF coverage should be 9/11 for both PMF configurations")
    intact_cov = coverage[coverage["mode"] == "intact"]
    if not (intact_cov.covered == 1).all():
        errors.append("Module 4 intact coverage should be 1/11 at the two configured linear resolutions")
if pdet is not None:
    pmf = pdet[pdet["mode"] == "pmf"]
    pmf_gene_scores = pmf[pmf.detector == "Bruker_Microflex_reflectron_R12000"].set_index("gene").score
    for gene in EXPECTED_PMF:
        if gene not in pmf_gene_scores or abs(float(pmf_gene_scores[gene]) - 1.0) > 1e-9:
            errors.append(f"PMF upper-bound score should be 1.0 for eligible gene {gene}")
    for gene in {"ompF", "oadB"}:
        if gene in pmf_gene_scores and abs(float(pmf_gene_scores[gene])) > 1e-9:
            errors.append(f"PMF score should be 0 for ineligible/unresolved gene {gene}")

# Module 5 demo checks
obs = load(DATA / "module5_preemption/observation_output_demo_v2.csv")
traj = load(DATA / "module5_preemption/observation_output_demo_v2_trajectories.csv")
panel = load(DATA / "module5_preemption/observation_output_demo_v2_panel.csv")
if obs is not None:
    if len(obs) != 11:
        errors.append("Bayesian demo output must contain 11 genes")
    for gene in ("oadB", "ompF"):
        row = obs[obs.gene == gene]
        if row.empty or int(row.iloc[0].detections) != 0:
            errors.append(f"Bayesian demo should generate zero detections for {gene} at scenario probability 0")
if traj is not None and len(traj) != 110:
    errors.append(f"Bayesian demo trajectory should contain 110 gene-wave rows, found {len(traj)}")
if panel is not None and set(panel.stage) != {"prior", "posterior_after_10_simulated_waves"}:
    errors.append("Bayesian demo panel file has unexpected stages")

# Figure files
fig_dir = ROOT / "results/figures/corrected"
if not fig_dir.is_dir():
    errors.append("Missing corrected figure directory results/figures/corrected")
else:
    for n in range(1, 6):
        stem = [p for p in fig_dir.glob(f"Figure_{n}_*")]
        for ext in ("png", "pdf", "tiff"):
            if not any(p.suffix.lower() == f".{ext}" for p in stem):
                errors.append(f"Missing Figure {n} {ext.upper()} output")

if errors:
    print("CORRECTED OUTPUT VALIDATION: FAILED")
    for e in errors:
        print(" -", e)
    sys.exit(1)

print("CORRECTED OUTPUT VALIDATION: PASSED")
print(" - Module 2: 51-gene partition and 21/22 threshold transition verified")
print(" - Module 3A: 9/11 complete-digest PMF-eligibility set verified")
print(" - Module 4: all-11 denominator; 1/11 intact and 9/11 PMF verified")
print(" - Module 5: simulated zero-observation controls and 10-wave trajectories verified")
print(" - Figures 1-5 exist in PNG, PDF and TIFF formats")

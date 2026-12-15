#!/usr/bin/env python3
"""Illustrative Bayesian update demo using explicit scenario probabilities.

IMPORTANT: these are user-defined scenario probabilities used to demonstrate the
update mechanism. They are not experimentally estimated MALDI detection rates and
are not the PMF upper-bound scores from Module 4.

The oadB scenario is set to 0 because the targeted NCP/ACV protein sequences were
identical and no differential protein-level PMF mass feature was independently
recovered. ompF is 0 because its predicted differential peptide is above 4,000 Da.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data/processed/module5_preemption"
OUT.mkdir(parents=True, exist_ok=True)

SCENARIO_P = {
    "yfeA": 0.95,
    "ygbD": 0.95,
    "cysG": 0.92,
    "rimI": 0.90,
    "dcm": 0.80,
    "STM4440": 0.75,
    "menD": 0.55,
    "sthE": 0.50,
    "ccmF": 0.60,
    "oadB": 0.00,
    "ompF": 0.00,
}
N_WAVES = 10
SEED = 42


def main():
    rng = np.random.default_rng(SEED)
    genes = list(SCENARIO_P)
    detections = {gene: 0 for gene in genes}
    alpha = {gene: 1.0 for gene in genes}
    beta = {gene: 1.0 for gene in genes}
    trajectory = []

    # Interleave observations by wave and gene, preserving deterministic seed use.
    for wave in range(1, N_WAVES + 1):
        for gene in genes:
            detected = int(rng.binomial(1, SCENARIO_P[gene]))
            detections[gene] += detected
            alpha[gene] += detected
            beta[gene] += 1 - detected
            trajectory.append({
                "wave": wave,
                "gene": gene,
                "simulated_detection": detected,
                "cumulative_detections": detections[gene],
                "observations": wave,
                "posterior_alpha": alpha[gene],
                "posterior_beta": beta[gene],
                "posterior_mean": alpha[gene] / (alpha[gene] + beta[gene]),
                "scenario_probability": SCENARIO_P[gene],
            })

    final_rows = []
    for gene in genes:
        post = alpha[gene] / (alpha[gene] + beta[gene])
        final_rows.append({
            "gene": gene,
            "scenario_probability": SCENARIO_P[gene],
            "detections": detections[gene],
            "observations": N_WAVES,
            "posterior_alpha": alpha[gene],
            "posterior_beta": beta[gene],
            "posterior_mean": post,
            "evidence_type": "simulated Bernoulli observations; scenario demonstration only",
        })

    final = pd.DataFrame(final_rows)
    traj = pd.DataFrame(trajectory)

    # Stable, explicit tie handling: preserve gene order from SCENARIO_P.
    prior = {gene: 0.5 for gene in genes}
    prior_panel = sorted(genes, key=lambda g: (-prior[g], genes.index(g)))[:3]
    post_lookup = dict(zip(final.gene, final.posterior_mean))
    post_panel = sorted(genes, key=lambda g: (-post_lookup[g], genes.index(g)))[:3]

    panel_summary = pd.DataFrame([
        {"stage": "prior", "rank": rank + 1, "gene": gene,
         "score": prior[gene], "panel_size": 3,
         "panel_cumulative_score": sum(prior[g] for g in prior_panel)}
        for rank, gene in enumerate(prior_panel)
    ] + [
        {"stage": "posterior_after_10_simulated_waves", "rank": rank + 1, "gene": gene,
         "score": post_lookup[gene], "panel_size": 3,
         "panel_cumulative_score": sum(post_lookup[g] for g in post_panel)}
        for rank, gene in enumerate(post_panel)
    ])

    final.to_csv(OUT / "observation_output_demo_v2.csv", index=False)
    traj.to_csv(OUT / "observation_output_demo_v2_trajectories.csv", index=False)
    panel_summary.to_csv(OUT / "observation_output_demo_v2_panel.csv", index=False)

    print("ILLUSTRATIVE BAYESIAN STATE UPDATE — SIMULATED DATA ONLY")
    print(f"Prior top-3:     {prior_panel}; cumulative Beta(1,1) mean score={sum(prior[g] for g in prior_panel):.4f}")
    print(f"Posterior top-3: {post_panel}; cumulative posterior mean={sum(post_lookup[g] for g in post_panel):.4f}")
    print("\nFinal posterior means:")
    for row in sorted(final_rows, key=lambda r: (-r["posterior_mean"], genes.index(r["gene"]))):
        print(f"  {row['gene']:8s} {row['detections']:2d}/{N_WAVES}  posterior={row['posterior_mean']:.4f}  scenario={row['scenario_probability']:.2f}")
    print("\nThese values are not experimental spectra, detection frequencies, or calibrated probabilities.")


if __name__ == "__main__":
    main()

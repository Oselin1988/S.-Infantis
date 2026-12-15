#!/usr/bin/env python3
"""Regenerate publication figures 1-5 from corrected processed CSV outputs.

Run after: Module 2 (if rerun), Module 3A complete digest, Module 4 corrected,
Module 5 panel ranking, and observation_output_demo_v2.py.
All figures are generated from repository CSVs; no plotted values are hard-coded.
"""
from __future__ import annotations

from pathlib import Path
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/processed"
OUT = ROOT / "results/figures/corrected"
OUT.mkdir(parents=True, exist_ok=True)

FILES = {
    "categories": DATA / "module2_latent/module2_gene_categories.csv",
    "vulnerability": DATA / "module2_latent/module2_vulnerability_curve.csv",
    "features": DATA / "module3a_maldi/module3a_consolidated_feature_table.csv",
    "pmf_summary": DATA / "module3a_maldi/module3a_pmf_gene_summary.csv",
    "coverage": DATA / "module4_vulnerability/module4_detector_coverage.csv",
    "intact_sweep": DATA / "module4_vulnerability/module4_intact_resolution_sweep.csv",
    "pmf_sweep": DATA / "module4_vulnerability/module4_pmf_resolution_sweep.csv",
    "matrix": DATA / "module4_vulnerability/module4_detection_matrix.csv",
    "pdetect": DATA / "module4_vulnerability/module4_pdetect.csv",
    "panel_curve": DATA / "module5_preemption/module5_panel_coverage.csv",
    "observations": DATA / "module5_preemption/observation_output_demo_v2.csv",
    "trajectories": DATA / "module5_preemption/observation_output_demo_v2_trajectories.csv",
    "panel_demo": DATA / "module5_preemption/observation_output_demo_v2_panel.csv",
}

GENE_ORDER = ["ompF", "dcm", "menD", "yfeA", "ygbD", "cysG", "STM4440", "rimI", "sthE", "oadB", "ccmF"]
CLEAN_SHIFT_GENES = ["cysG", "rimI", "ygbD", "yfeA"]

# Muted, consistent journal palette. Matplotlib defaults are used for individual
# series; colors are not semantic data values.
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 10,
    "axes.labelsize": 9,
    "legend.fontsize": 8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "figure.dpi": 160,
    "savefig.dpi": 600,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def read_csv(key: str) -> pd.DataFrame:
    path = FILES[key]
    if not path.is_file():
        raise FileNotFoundError(f"Missing required figure input {key}: {path}")
    return pd.read_csv(path)


def save_figure(fig: plt.Figure, stem: str):
    for ext in ("png", "pdf", "tiff"):
        kwargs = {"bbox_inches": "tight"}
        if ext == "tiff":
            kwargs["pil_kwargs"] = {"compression": "tiff_lzw"}
        fig.savefig(OUT / f"{stem}.{ext}", **kwargs)
    plt.close(fig)


def fig1():
    cats = read_csv("categories")
    vuln = read_csv("vulnerability")
    counts = cats["category"].value_counts().reindex(
        ["mutation_only", "expression_only", "coupled", "neither"], fill_value=0
    )
    required_total = int(counts.sum())
    if required_total != 51:
        raise ValueError(f"Figure 1 expects 51 genes, found {required_total}")

    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2), gridspec_kw={"width_ratios": [0.95, 1.55]})
    labels = ["Mutation-only", "Expression-only", "Coupled", "Neither"]
    wedges, _ = axes[0].pie(
        counts.values,
        startangle=90,
        wedgeprops={"width": 0.42, "edgecolor": "white", "linewidth": 1.2},
    )
    axes[0].legend(
        wedges,
        [f"{label}: {count} ({count/required_total:.1%})" for label, count in zip(labels, counts.values)],
        loc="lower center", bbox_to_anchor=(0.5, -0.24), frameon=False, ncol=2,
    )
    axes[0].text(0, 0.04, str(required_total), ha="center", va="center", fontsize=20, fontweight="bold")
    axes[0].text(0, -0.16, "genes", ha="center", va="center", fontsize=9)
    axes[0].set_title("A  Identity–state gene categories", loc="left", fontweight="bold")

    x = vuln["frac_reverted"].to_numpy(dtype=float) * 100
    y = vuln["normalized_state_signal_retention"].to_numpy(dtype=float) * 100
    axes[1].plot(x, y, marker="o", markersize=2.5, linewidth=1.8)
    axes[1].axhline(50, linestyle="--", linewidth=1.0)
    axes[1].set(
        xlim=(0, 100),
        ylim=(-3, 105),
        xlabel="Expression-associated genes computationally reverted (%)",
        ylabel="Remaining normalized state-signal retention (%)",
    )
    axes[1].set_title(
        "B  State-signal vulnerability simulation",
        loc="left",
        fontweight="bold",
    )
    axes[1].grid(False)
    fig.tight_layout()
    save_figure(fig, "Figure_1_identity_state_vulnerability")
    first_below_count = int(
        vuln.loc[
            vuln["normalized_state_signal_retention"] < 0.5,
            "n_reverted"
        ].iloc[0]
    )
    return {
        "category_counts": counts.to_dict(),
        "first_below_50_percent_reversions": first_below_count,
    }


def fig2():
    feat = read_csv("features").set_index("gene").loc[GENE_ORDER].reset_index()
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 5.0), gridspec_kw={"width_ratios": [1.15, 1.0]})
    y = np.arange(len(feat))
    masses = feat["intact_mass_ncp"].astype(float).to_numpy() / 1000
    axes[0].axvspan(2, 20, alpha=0.12, label="2–20 kDa intact window")
    axes[0].scatter(masses, y, s=28, zorder=3)
    for yi, mass in zip(y, masses):
        axes[0].text(mass * 1.02, yi, f"{mass:.1f}", va="center", fontsize=7)
    axes[0].set_xscale("log")
    axes[0].set_yticks(y, feat.gene)
    axes[0].invert_yaxis()
    axes[0].set_xlabel("NCP intact protein mass (kDa; log scale)")
    axes[0].set_title("A  Intact-protein mass landscape", loc="left", fontweight="bold")
    axes[0].legend(frameon=False, loc="lower right")
    axes[0].grid(axis="x", alpha=0.18)

    sub = feat.set_index("gene").loc[CLEAN_SHIFT_GENES].reset_index()
    for yi, row in enumerate(sub.itertuples()):
        ncp_m, acv_m = float(row.pmf_mass_ncp), float(row.pmf_mass_acv)
        axes[1].plot([ncp_m, acv_m], [yi, yi], linewidth=1.3)
        axes[1].scatter([ncp_m], [yi], marker="o", s=30, label="NCP" if yi == 0 else None)
        axes[1].scatter([acv_m], [yi], marker="s", s=30, label="ACV" if yi == 0 else None)
        delta = acv_m - ncp_m
        axes[1].text(max(ncp_m, acv_m) + 22, yi, f"Δ {delta:+.2f} Da", va="center", fontsize=7)
    axes[1].set_yticks(np.arange(len(sub)), sub.gene)
    axes[1].invert_yaxis()
    axes[1].set_xlabel("Representative differential peptide mass [M+H]⁺ (Da)")
    axes[1].set_title("B  Four clean single-peptide shifts", loc="left", fontweight="bold")
    axes[1].legend(frameon=False, loc="lower right")
    axes[1].grid(axis="x", alpha=0.18)
    fig.suptitle("Theoretical mass features derived from NCP and ACV protein sequences", fontweight="bold", y=1.02)
    fig.tight_layout()
    save_figure(fig, "Figure_2_mass_feature_landscape")


def fig3():
    matrix = read_csv("matrix").set_index("gene").loc[GENE_ORDER]
    intact = read_csv("intact_sweep")
    pmf = read_csv("pmf_sweep")
    mat = matrix[["intact_R1500", "intact_R13000", "pmf_complete_digest_700_4000"]].to_numpy(dtype=float)

    fig, axes = plt.subplots(1, 2, figsize=(10.8, 5.1), gridspec_kw={"width_ratios": [1.15, 1.0]})
    im = axes[0].imshow(mat, aspect="auto", vmin=0, vmax=1, cmap="Blues")
    axes[0].set_yticks(np.arange(len(GENE_ORDER)), GENE_ORDER)
    axes[0].set_xticks([0, 1, 2], ["Intact\nR=1,500", "Intact\nR=13,000", "Tryptic PMF\n700–4,000 Da"])
    axes[0].set_title("A  Per-gene theoretical eligibility", loc="left", fontweight="bold")
    axes[0].set_xticks(np.arange(-.5, 3, 1), minor=True)
    axes[0].set_yticks(np.arange(-.5, len(GENE_ORDER), 1), minor=True)
    axes[0].grid(which="minor", color="white", linewidth=1.4)
    axes[0].tick_params(which="minor", bottom=False, left=False)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            axes[0].text(j, i, "✓" if mat[i, j] else "—", ha="center", va="center", fontsize=10,
                         color="white" if mat[i, j] else "#555555")

    axes[1].plot(intact.R, intact.fraction * 100, marker="o", linewidth=1.8, label="Intact protein")
    axes[1].plot(pmf.R, pmf.fraction * 100, marker="s", linewidth=1.8,
                 label="PMF window-based eligibility")
    axes[1].set_xscale("log")
    axes[1].set(xlabel="Nominal resolving power, R", ylabel="Genes eligible (%)", ylim=(-3, 105))
    axes[1].set_title("B  Coverage across the resolution sweep", loc="left", fontweight="bold")
    axes[1].legend(frameon=False, loc="center right")
    axes[1].grid(alpha=0.2)
    fig.suptitle("Modality-bounded coverage across 11 identity genes", fontweight="bold", y=1.02)
    fig.tight_layout()
    save_figure(fig, "Figure_3_modality_coverage_resolution")


def fig4():
    pdet = read_csv("pdetect")
    intact_name = "Bruker_Microflex_linear_R1500"
    pmf_name = "Bruker_Microflex_reflectron_R12000"
    int_df = pdet[(pdet.detector == intact_name) & (pdet["mode"] == "intact")].set_index("gene").loc[GENE_ORDER]
    pmf_df = pdet[(pdet.detector == pmf_name) & (pdet["mode"] == "pmf")].set_index("gene").loc[GENE_ORDER]
    panel = read_csv("panel_curve")

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.8), gridspec_kw={"width_ratios": [1.25, 1.0]})
    y = np.arange(len(GENE_ORDER))
    axes[0].barh(y - 0.18, int_df.score.to_numpy(), height=0.34, label="Intact: Gaussian model score")
    axes[0].barh(y + 0.18, pmf_df.score.to_numpy(), height=0.34, label="PMF: theoretical upper-bound score")
    axes[0].set_yticks(y, GENE_ORDER)
    axes[0].invert_yaxis()
    axes[0].set(xlim=(0, 1.05), xlabel="Model score / eligibility upper bound")
    axes[0].set_title("A  Gene-level scores by modality", loc="left", fontweight="bold")
    axes[0].legend(frameon=False, loc="lower right")
    axes[0].grid(axis="x", alpha=0.18)

    for mode, label in [("intact", "Intact"), ("pmf", "Tryptic PMF")]:
        sub = panel[panel["mode"] == mode].sort_values("K")
        axes[1].plot(sub.K, sub.cumulative_score, marker="o", linewidth=1.8, label=label)
    axes[1].set(xlim=(1, 11), xticks=range(1, 12), xlabel="Panel size (K)",
                ylabel="Cumulative score (sum of top-K values)")
    axes[1].set_title("B  Marginal panel coverage", loc="left", fontweight="bold")
    axes[1].legend(frameon=False)
    axes[1].grid(alpha=0.2)
    fig.suptitle("Model-derived feature scores and panel design", fontweight="bold", y=1.02)
    fig.tight_layout()
    save_figure(fig, "Figure_4_probabilistic_scores_panel_design")


def fig5():
    traj = read_csv("trajectories")
    final = read_csv("observations")
    panel = read_csv("panel_demo")
    pivot = traj.pivot(index="wave", columns="gene", values="posterior_mean")
    genes = [g for g in GENE_ORDER if g in pivot.columns]
    prior_panel = panel[panel.stage == "prior"].sort_values("rank")
    post_panel = panel[panel.stage == "posterior_after_10_simulated_waves"].sort_values("rank")

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.9), gridspec_kw={"width_ratios": [1.4, 1.0]})
    for gene in genes:
        axes[0].plot(pivot.index, pivot[gene], marker=".", markersize=3, linewidth=1.2, label=gene)
    axes[0].axhline(0.5, linewidth=0.8, linestyle="--")
    axes[0].set(xlim=(1, 10), ylim=(0, 1.02), xticks=range(1, 11),
                xlabel="Simulated observation wave", ylabel="Beta(1,1) posterior mean")
    axes[0].set_title("A  Posterior updates from simulated observations", loc="left", fontweight="bold")
    axes[0].legend(frameon=False, ncol=2, fontsize=7, loc="lower right")
    axes[0].grid(alpha=0.18)

    labels = ["Prior panel", "Posterior panel"]
    panel_values = [prior_panel.score.to_numpy(dtype=float), post_panel.score.to_numpy(dtype=float)]
    names = [prior_panel.gene.tolist(), post_panel.gene.tolist()]
    x = np.arange(3)
    width = 0.34
    axes[1].bar(x - width/2, panel_values[0], width, label="Prior")
    axes[1].bar(x + width/2, panel_values[1], width, label="Posterior")
    axes[1].set_xticks(x, [f"Rank {i}" for i in range(1, 4)])
    axes[1].set_ylim(0, 1.05)
    axes[1].set_ylabel("Gene-level posterior / prior mean")
    axes[1].set_title("B  Top-three panel re-ranking", loc="left", fontweight="bold")
    axes[1].legend(frameon=False)
    axes[1].grid(axis="y", alpha=0.18)
    # Label the genes selected at each rank and make the scenario status explicit.
    for i in range(3):
        axes[1].text(x[i] - width/2, panel_values[0][i] + 0.025, names[0][i], ha="center", fontsize=7, rotation=35)
        axes[1].text(x[i] + width/2, panel_values[1][i] + 0.025, names[1][i], ha="center", fontsize=7, rotation=35)
    prior_total = float(prior_panel.panel_cumulative_score.iloc[0])
    post_total = float(post_panel.panel_cumulative_score.iloc[0])
    axes[1].text(0.5, -0.27, f"Panel sum: {prior_total:.2f} → {post_total:.2f}",
                 transform=axes[1].transAxes, ha="center", fontsize=8)
    fig.suptitle("Illustrative Bayesian update of the computational twin (simulated data)", fontweight="bold", y=1.02)
    fig.tight_layout()
    save_figure(fig, "Figure_5_simulated_bayesian_state_update")


def main():
    for key, path in FILES.items():
        if not path.is_file():
            raise FileNotFoundError(f"Missing input '{key}': {path}")
    summary = fig1()
    fig2()
    fig3()
    fig4()
    fig5()
    manifest = [
        "CORRECTED FIGURE GENERATION MANIFEST",
        f"Repository: {ROOT}",
        f"Output directory: {OUT}",
        "Figures generated: 1-5; each saved as PNG, PDF and TIFF.",
        "Source CSVs: Module 2 gene categories and vulnerability; Module 3A complete-digest table and PMF summary; Module 4 coverage, resolution, matrix and scores; Module 5 panel and simulated Bayesian trajectories.",
        "No NCP/ACV MALDI spectra were available. Figures show theoretical predictions and simulated update demonstrations only.",
        f"Figure 1 category counts: {summary['category_counts']}",
        f"First point below 50% state signal: {summary['first_below_50_percent_reversions']} reversions.",
        "Check all captions and manuscript numerical claims against the source CSVs before submission.",
    ]
    (OUT / "FIGURE_GENERATION_MANIFEST.txt").write_text("\n".join(manifest) + "\n")
    print("Generated corrected Figures 1-5 in:", OUT)
    for p in sorted(OUT.glob("Figure_*")):
        print(p.name, f"({p.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()

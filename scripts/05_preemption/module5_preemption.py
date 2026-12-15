#!/usr/bin/env python3
"""Module 5A-C: panel ranking from the corrected Module 4 outputs.

This script does not reimplement or override Module 4 detection calculations.
It consumes module4_pdetect.csv, retaining the distinction between intact Gaussian
model scores and PMF theoretical upper-bound eligibility scores.
"""
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/processed"
SOURCE = DATA / "module4_vulnerability/module4_pdetect.csv"
OUT = DATA / "module5_preemption"
OUT.mkdir(parents=True, exist_ok=True)
GENE_ORDER = ["ompF", "dcm", "menD", "yfeA", "ygbD", "cysG", "STM4440", "rimI", "sthE", "oadB", "ccmF"]


def main():
    if not SOURCE.is_file():
        raise FileNotFoundError("Run scripts/04_vulnerability/module4_recompute_corrected.py first")
    df = pd.read_csv(SOURCE)
    required = {"detector", "mode", "gene", "score", "score_basis"}
    if not required.issubset(df.columns):
        raise ValueError(f"Module 4 output lacks required columns: {sorted(required-set(df.columns))}")

    panel_rows = []
    curve_rows = []
    for mode, detector, outfile in [
        ("intact", "Bruker_Microflex_linear_R1500", "module5_panel_intact.csv"),
        ("pmf", "Bruker_Microflex_reflectron_R12000", "module5_panel_pmf.csv"),
    ]:
        sub = df[(df["mode"] == mode) & (df.detector == detector)].copy()
        if set(sub.gene) != set(GENE_ORDER) or len(sub) != 11:
            raise ValueError(f"Expected all 11 genes for {detector}")
        sub["gene_order"] = sub.gene.map({g: i for i, g in enumerate(GENE_ORDER)})
        sub = sub.sort_values(["score", "gene_order"], ascending=[False, True]).reset_index(drop=True)
        sub["rank"] = range(1, len(sub) + 1)
        sub.to_csv(OUT / outfile, index=False)
        for K in range(1, 12):
            curve_rows.append({
                "mode": mode,
                "detector": detector,
                "K": K,
                "cumulative_score": float(sub.head(K).score.sum()),
                "selected_genes": ";".join(sub.head(K).gene.tolist()),
                "score_interpretation": (
                    "intact Gaussian model-derived score" if mode == "intact"
                    else "PMF theoretical upper-bound eligibility score; not calibrated probability"
                ),
            })
        print(f"\n{mode.upper()} panel ranking ({detector})")
        for _, row in sub.iterrows():
            print(f"  {int(row['rank']):2d}. {row.gene:8s} score={row.score:.4f} | {row.score_basis}")

    pd.DataFrame(curve_rows).to_csv(OUT / "module5_panel_coverage.csv", index=False)
    print(f"\nSaved Module 5 panel outputs under {OUT}")


if __name__ == "__main__":
    main()

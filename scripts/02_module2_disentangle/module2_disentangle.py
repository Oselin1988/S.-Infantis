#!/usr/bin/env python3
"""
Module 2: Identity-state representation and normalized
state-signal vulnerability simulation for Salmonella Infantis NCP/ACV.

Corrections:
- Uses absolute aggregated expression direction for state membership.
- Does not interpret union-selected contingency tests inferentially.
- Explicitly clears the sthE protein direction where it is unreported.
- Uses NumPy default_rng(seed=42).
- Reports normalized state-signal retention, not detector confidence.
- Performs a separate cysG sensitivity analysis.
"""

import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
IN = ROOT / "data/processed/module1_omics/gene_level_state_table.csv"
OUT = ROOT / "data/processed/module2_latent"
OUT.mkdir(parents=True, exist_ok=True)

SEED = 42

EXPECTED_COUNTS = {
    "mutation_only": 9,
    "expression_only": 40,
    "coupled": 2,
    "neither": 0,
}

# ------------------------------------------------------------
# 1. Read and validate input
# ------------------------------------------------------------

if not IN.is_file():
    raise FileNotFoundError(f"Input file not found: {IN}")

df = pd.read_csv(IN)

required = {
    "gene", "mutation_type", "transcript_dir", "protein_dir", "pathway"
}
missing = required.difference(df.columns)

if missing:
    raise ValueError(f"Missing required columns: {sorted(missing)}")

if df["gene"].isna().any():
    raise ValueError("Missing gene identifiers in Module 2 input.")

if df["gene"].duplicated().any():
    duplicates = df.loc[df["gene"].duplicated(), "gene"].tolist()
    raise ValueError(f"Duplicate gene identifiers: {duplicates}")

# ------------------------------------------------------------
# 2. Apply documented direction overrides
# ------------------------------------------------------------

# These direction assignments reflect the source-paper evidence
# used in the original study representation.
#
# Importantly, an empty value is an intentional assignment:
# sthE protein direction is unreported and must remain blank.

direction_overrides = {
    "cysG": {"transcript_dir": "up", "protein_dir": "down"},
    "ompF": {"transcript_dir": "down", "protein_dir": "down"},
    "sthE": {"transcript_dir": "down", "protein_dir": ""},
}

for gene, assignments in direction_overrides.items():
    idx = df.index[df["gene"] == gene]

    if len(idx) != 1:
        raise ValueError(
            f"Expected exactly one row for {gene}; found {len(idx)}"
        )

    for column, value in assignments.items():
        df.loc[idx, column] = value

# ------------------------------------------------------------
# 3. Encode mutation and expression directions
# ------------------------------------------------------------

mutation_type = (
    df["mutation_type"]
    .fillna("")
    .astype(str)
    .str.strip()
)

mutation = (mutation_type != "").astype(int).to_numpy()

def encode_direction(series, column_name):
    normalized = (
        series.fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
    )

    mapping = {"": 0, "up": 1, "down": -1}
    unknown = sorted(set(normalized) - set(mapping))

    if unknown:
        raise ValueError(
            f"Unexpected values in {column_name}: {unknown}"
        )

    return normalized.map(mapping).astype(int).to_numpy()


transcript = encode_direction(df["transcript_dir"], "transcript_dir")
protein = encode_direction(df["protein_dir"], "protein_dir")

# Aggregated direction can be -1, 0 or +1.
expression = np.sign(transcript + protein).astype(int)

has_mut = mutation == 1

# Both increased and decreased expression represent state evidence.
has_exp = np.abs(expression) == 1

# ------------------------------------------------------------
# 4. Four-category identity-state representation
# ------------------------------------------------------------

category = np.select(
    [
        has_mut & has_exp,
        has_mut & ~has_exp,
        ~has_mut & has_exp,
    ],
    [
        "coupled",
        "mutation_only",
        "expression_only",
    ],
    default="neither",
)

category_counts = {
    name: int(np.sum(category == name))
    for name in ("mutation_only", "expression_only", "coupled", "neither")
}

print("========== IDENTITY-STATE PARTITION ==========")
print(f"Total genes: {len(df)}")

for name, count in category_counts.items():
    print(f"{name:18s}: {count}")

# These are the already established corrected project results.
if len(df) != 51:
    raise RuntimeError(
        f"Expected 51 unique genes; observed {len(df)}"
    )

if category_counts != EXPECTED_COUNTS:
    raise RuntimeError(
        "The category counts differ from the validated partition.\n"
        f"Expected: {EXPECTED_COUNTS}\n"
        f"Observed: {category_counts}"
    )

mutation_count = int(has_mut.sum())
state_count = int(has_exp.sum())

if mutation_count != 11 or state_count != 42:
    raise RuntimeError(
        f"Unexpected candidate counts: mutation={mutation_count}, "
        f"expression-state={state_count}"
    )

# Store the gene-level results.
df["transcript_score"] = transcript
df["protein_score"] = protein
df["expression_score"] = expression
df["mutation_score"] = mutation
df["expression_state_associated"] = has_exp
df["category"] = category

# ------------------------------------------------------------
# 5. Descriptive contingency table only
# ------------------------------------------------------------

# This table is generated for transparent descriptive reporting.
# The analysis universe is the union of mutation candidates and
# expression-associated genes, so the neither cell is structurally
# absent. No chi-square or Fisher test is used or interpreted.

mutation_series = pd.Series(
    has_mut,
    name="Source mutation candidate"
)

expression_series = pd.Series(
    has_exp,
    name="Expression-state associated"
)

contingency = pd.crosstab(
    mutation_series,
    expression_series,
    dropna=False,
).reindex(
    index=[False, True],
    columns=[False, True],
    fill_value=0,
)

contingency.index = ["No", "Yes"]
contingency.columns = ["No", "Yes"]

print("\n========== DESCRIPTIVE CONTINGENCY TABLE ==========")
print(contingency)

# ------------------------------------------------------------
# 6. Normalized state-signal retention simulation
# ------------------------------------------------------------

def build_vulnerability_curve(state_mask, mutation_candidate_count, seed):
    """
    Sequentially remove state-bearing gene contributions.

    Each state-bearing gene contributes one unit to the initial
    normalized state signal. This is a computational ablation,
    not biological reversion or measured detector performance.
    """

    state_mask = np.asarray(state_mask, dtype=bool)

    eligible_indices = np.flatnonzero(state_mask)
    original_signal = int(len(eligible_indices))

    if original_signal == 0:
        raise ValueError("No state-bearing genes are available.")

    rng = np.random.default_rng(seed)
    revert_order = rng.permutation(eligible_indices)

    rows = []

    for n in range(original_signal + 1):
        reverted = np.zeros_like(state_mask, dtype=bool)
        reverted[revert_order[:n]] = True

        remaining_signal = int(np.sum(state_mask & ~reverted))
        retention = remaining_signal / original_signal

        rows.append({
            "n_reverted": n,
            "frac_reverted": n / original_signal,
            "state_signal": remaining_signal,
            "identity_signal": mutation_candidate_count,
            "normalized_state_signal_retention": retention,
        })

    curve = pd.DataFrame(rows)

    below_threshold = curve[
        curve["normalized_state_signal_retention"] < 0.50
    ]

    escape_n = (
        int(below_threshold.iloc[0]["n_reverted"])
        if not below_threshold.empty
        else None
    )

    escape_fraction = (
        escape_n / original_signal
        if escape_n is not None
        else None
    )

    return curve, escape_n, escape_fraction


# Main analysis: 42 state-bearing genes.
baseline_curve, baseline_escape_n, baseline_escape_fraction = (
    build_vulnerability_curve(
        has_exp,
        mutation_count,
        SEED,
    )
)

baseline_path = OUT / "module2_vulnerability_curve.csv"
baseline_curve.to_csv(baseline_path, index=False)

# ------------------------------------------------------------
# 7. cysG sensitivity analysis
# ------------------------------------------------------------

# The primary sign-sum classifies cysG as mutation-only because
# transcript direction is up and protein direction is down.
# Sensitivity analysis overrides that classification and treats
# cysG as state-associated.

cysg_idx = df.index[df["gene"] == "cysG"]

if len(cysg_idx) != 1:
    raise RuntimeError("Could not uniquely identify cysG.")

sensitivity_mask = has_exp.copy()
sensitivity_mask[int(cysg_idx[0])] = True

if int(sensitivity_mask.sum()) != 43:
    raise RuntimeError(
        "Expected 43 state-bearing genes in cysG sensitivity analysis."
    )

sensitivity_curve, sensitivity_escape_n, sensitivity_escape_fraction = (
    build_vulnerability_curve(
        sensitivity_mask,
        mutation_count,
        SEED,
    )
)

sensitivity_path = OUT / "module2_vulnerability_sensitivity.csv"
sensitivity_curve.to_csv(sensitivity_path, index=False)

# ------------------------------------------------------------
# 8. Threshold and retention values
# ------------------------------------------------------------

def retention_at(curve, n):
    selected = curve.loc[curve["n_reverted"] == n]

    if selected.empty:
        return None

    return float(
        selected["normalized_state_signal_retention"].iloc[0]
    )


baseline_before = (
    retention_at(baseline_curve, baseline_escape_n - 1)
    if baseline_escape_n is not None else None
)

baseline_at = (
    retention_at(baseline_curve, baseline_escape_n)
    if baseline_escape_n is not None else None
)

sensitivity_before = (
    retention_at(sensitivity_curve, sensitivity_escape_n - 1)
    if sensitivity_escape_n is not None else None
)

sensitivity_at = (
    retention_at(sensitivity_curve, sensitivity_escape_n)
    if sensitivity_escape_n is not None else None
)

print("\n========== BASELINE VULNERABILITY ==========")
print(f"State-bearing genes: {state_count}")
print(f"Mutation-candidate genes retained: {mutation_count}")
print(
    f"First point below 50% retention: "
    f"{baseline_escape_n}/{state_count} "
    f"({100 * baseline_escape_fraction:.1f}%)"
)
print(f"Retention immediately before threshold: {100 * baseline_before:.1f}%")
print(f"Retention at threshold: {100 * baseline_at:.1f}%")

print("\n========== cysG SENSITIVITY ANALYSIS ==========")
print("Sensitivity classification: cysG treated as coupled")
print(f"State-bearing genes: {int(sensitivity_mask.sum())}")
print(
    f"First point below 50% retention: "
    f"{sensitivity_escape_n}/{int(sensitivity_mask.sum())} "
    f"({100 * sensitivity_escape_fraction:.1f}%)"
)
print(
    f"Retention immediately before threshold: "
    f"{100 * sensitivity_before:.1f}%"
)
print(f"Retention at threshold: {100 * sensitivity_at:.1f}%")

# ------------------------------------------------------------
# 9. Pathway summary
# ------------------------------------------------------------

pathway_labels = (
    df["pathway"]
    .fillna("Unspecified")
    .replace("", "Unspecified")
)

pathway_tab = pd.crosstab(
    pathway_labels,
    pd.Series(category, name="category"),
)

# ------------------------------------------------------------
# 10. Save all outputs
# ------------------------------------------------------------

category_path = OUT / "module2_gene_categories.csv"
pathway_path = OUT / "module2_pathway_crosstab.csv"
contingency_path = OUT / "module2_mutation_expression_crosstab.csv"
summary_path = OUT / "module2_summary.txt"

df.to_csv(category_path, index=False)
pathway_tab.to_csv(pathway_path)
contingency.to_csv(contingency_path)

with summary_path.open("w") as f:
    f.write("Module 2 — Identity-state and vulnerability summary\n")
    f.write("===================================================\n\n")
    f.write(f"Input: {IN}\n")
    f.write(f"Total genes: {len(df)}\n")
    f.write(f"Source-defined mutation candidates: {mutation_count}\n")
    f.write(f"Expression-state-associated genes: {state_count}\n\n")

    f.write("Four-category descriptive partition:\n")
    for name, count in category_counts.items():
        f.write(f"  {name:18s}: {count}\n")

    f.write(
        "\nStatistical interpretation:\n"
        "  The mutation/expression contingency table is descriptive only.\n"
        "  The analysis universe is the union of mutation candidates and\n"
        "  expression-associated genes; the neither cell is absent by\n"
        "  construction. No chi-square or Fisher inferential test was\n"
        "  used to claim biological coupling or independence.\n\n"
    )

    f.write("Baseline vulnerability simulation:\n")
    f.write(f"  Initial state-bearing genes: {state_count}\n")
    f.write(f"  Mutation-candidate count retained: {mutation_count}\n")
    f.write(
        f"  First point below 50% retention: "
        f"{baseline_escape_n}/{state_count} "
        f"({100 * baseline_escape_fraction:.1f}%)\n"
    )
    f.write(
        f"  Retention immediately before threshold: "
        f"{100 * baseline_before:.1f}%\n"
    )
    f.write(
        f"  Retention at threshold: {100 * baseline_at:.1f}%\n\n"
    )

    f.write("cysG sensitivity analysis:\n")
    f.write("  cysG reclassified as coupled for sensitivity analysis.\n")
    f.write(
        f"  State-bearing genes: {int(sensitivity_mask.sum())}\n"
    )
    f.write(
        f"  First point below 50% retention: "
        f"{sensitivity_escape_n}/{int(sensitivity_mask.sum())} "
        f"({100 * sensitivity_escape_fraction:.1f}%)\n"
    )
    f.write(
        f"  Retention immediately before threshold: "
        f"{100 * sensitivity_before:.1f}%\n"
    )
    f.write(
        f"  Retention at threshold: {100 * sensitivity_at:.1f}%\n\n"
    )

    f.write(
        "Interpretation:\n"
        "  The simulation progressively removes expression-derived\n"
        "  state contributions. It does not simulate biological reversion,\n"
        "  experimental detection, or diagnostic confidence. The fixed\n"
        "  mutation-candidate count is a representation of the source-\n"
        "  defined identity set, not a measured detector performance.\n"
    )

print("\n========== MODULE 2 OUTPUT FILES ==========")
for path in (
    category_path,
    pathway_path,
    contingency_path,
    baseline_path,
    sensitivity_path,
    summary_path,
):
    print(path)

print("\nMODULE 2 CORRECTED RUN: PASSED")

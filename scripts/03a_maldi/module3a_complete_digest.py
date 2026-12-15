#!/usr/bin/env python3
"""Recompute NCP/ACV intact masses and complete tryptic-digest features.

This replaces the old LT2-reference / single-representative-peptide workflow.
It uses the Prodigal-predicted proteins from the paired NCP and ACV assemblies.

Digest definition: trypsin cleaves C-terminal to K/R unless the next residue is P;
0, 1, and 2 missed cleavages are enumerated. Peptide mass is monoisotopic [M+H]+.
Masses are rounded to 0.001 Da for feature-set comparisons; I and L therefore
remain isobaric and are not treated as different mass features.

A gene is PMF-eligible if at least one NCP-specific or ACV-specific unique peptide
mass lies in the 700-4,000 Da window. Duplicate missed-cleavage peptide forms with
the same mass are collapsed as one mass feature, not independent markers.
No MALDI detection is claimed: these are theoretical sequence-derived features.
"""
from __future__ import annotations

import csv
import math
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
NCP_FAA = ROOT / "results/tables/CP167167_proteins.faa"
ACV_FAA = ROOT / "results/tables/CP167169_proteins.faa"
OUT = ROOT / "data/processed/module3a_maldi"
OUT.mkdir(parents=True, exist_ok=True)

PMF_MIN, PMF_MAX = 700.0, 4000.0
INTACT_MIN, INTACT_MAX = 2000.0, 20000.0
MAX_MISSED_CLEAVAGES = 2

# IDs are the gene-to-Prodigal mappings from the repository's consolidated table.
# They are explicitly checked against the FASTA files before any output is written.
TARGETS = {
    "ompF":    ("CP167167.1_2621", "CP167169.1_2623", "missense", "peak_shift"),
    "dcm":     ("CP167167.1_1695", "CP167169.1_1696", "missense", "cleavage_change"),
    "menD":    ("CP167167.1_1406", "CP167169.1_1406", "stop_gained", "truncation_pattern"),
    "yfeA":    ("CP167167.1_1304", "CP167169.1_1303", "missense", "peak_shift"),
    "ygbD":    ("CP167167.1_1005", "CP167169.1_1005", "missense", "peak_shift"),
    "cysG":    ("CP167167.1_358",  "CP167169.1_358",  "missense", "peak_shift"),
    "STM4440": ("CP167167.1_3707", "CP167169.1_3711", "missense", "cleavage_change"),
    "rimI":    ("CP167167.1_3596", "CP167169.1_3600", "missense", "peak_shift"),
    "sthE":    ("CP167167.1_3566", "CP167169.1_3570", "stop_gained", "truncation_pattern"),
    "oadB":    ("CP167167.1_2813", "CP167169.1_2815", "source_reported_deletion", "unresolved"),
    "ccmF":    ("CP167167.1_24",   "CP167169.1_24",   "frameshift", "truncation_pattern"),
}

# One-based amino-acid mutation positions and reference/alternate residues for
# source-reported missense changes. These allow exact NCP/ACV site-spanning
# peptide pairing for simple substitutions; cleavage-site substitutions are
# described by their complete-digest mass sets instead of a misleading single Δ.
MUTATION_SITES = {
    "ompF": (124, "D", "N"),
    "dcm": (253, "G", "R"),
    "yfeA": (482, "S", "F"),
    "ygbD": (301, "G", "D"),
    "cysG": (303, "D", "A"),
    "STM4440": (19, "E", "K"),
    "rimI": (131, "P", "L"),
}

AA = {
    "G": 57.021464, "A": 71.037114, "S": 87.032028, "P": 97.052764,
    "V": 99.068414, "T": 101.047678, "C": 103.009184, "L": 113.084064,
    "I": 113.084064, "N": 114.042927, "D": 115.026943, "Q": 128.058578,
    "K": 128.094963, "E": 129.042593, "M": 131.040485, "H": 137.058912,
    "F": 147.068414, "R": 156.101111, "Y": 163.063329, "W": 186.079313,
}
H2O = 18.010565
PROTON = 1.007276


def read_fasta(path: Path) -> Dict[str, str]:
    if not path.is_file():
        raise FileNotFoundError(f"Required Prodigal protein FASTA not found: {path}")
    records: Dict[str, str] = {}
    name = None
    chunks: List[str] = []
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = "".join(chunks).rstrip("*").upper()
                raw_name = line[1:].split()[0]
                name = raw_name.rsplit("|", 1)[-1]
                if name in records:
                    raise ValueError(f"Duplicate FASTA identifier after normalization: {name}")
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records[name] = "".join(chunks).rstrip("*").upper()
    return records


def mass_mh(sequence: str) -> float:
    sequence = sequence.rstrip("*").upper()
    unknown = sorted(set(sequence) - set(AA))
    if unknown:
        raise ValueError(f"Unsupported amino-acid symbols in peptide/protein: {unknown}")
    if not sequence:
        raise ValueError("Cannot calculate the mass of an empty sequence")
    return round(sum(AA[residue] for residue in sequence) + H2O + PROTON, 3)


def complete_tryptic_digest(sequence: str, max_missed: int = 2):
    """Return all unique positional peptide instances with 0..max_missed missed cuts."""
    sequence = sequence.rstrip("*").upper()
    if not sequence:
        return []
    unknown = sorted(set(sequence) - set(AA))
    if unknown:
        raise ValueError(f"Unsupported amino-acid symbols in protein sequence: {unknown}")

    boundaries = [0]
    for i, residue in enumerate(sequence[:-1]):
        if residue in "KR" and sequence[i + 1] != "P":
            boundaries.append(i + 1)
    boundaries.append(len(sequence))

    peptides = []
    n_segments = len(boundaries) - 1
    for start_segment in range(n_segments):
        for missed in range(max_missed + 1):
            end_segment = start_segment + missed + 1
            if end_segment > n_segments:
                break
            start = boundaries[start_segment]
            end = boundaries[end_segment]
            peptide = sequence[start:end]
            peptides.append({
                "start_1based": start + 1,
                "end_1based": end,
                "missed_cleavages": missed,
                "peptide": peptide,
                "mass_MH_Da": mass_mh(peptide),
            })
    return peptides


def site_spanning_peptide(sequence: str, one_based_position: int):
    """Return the zero-missed-cleavage peptide containing a 1-based residue."""
    target = one_based_position - 1
    candidates = [p for p in complete_tryptic_digest(sequence, 0)
                  if p["start_1based"] - 1 <= target < p["end_1based"]]
    if len(candidates) != 1:
        raise ValueError(f"Could not uniquely map site {one_based_position} to a tryptic peptide")
    return candidates[0]


def aggregate_by_mass(peptides):
    grouped = defaultdict(list)
    for peptide in peptides:
        grouped[round(float(peptide["mass_MH_Da"]), 3)].append(peptide)
    return dict(grouped)


def mass_list(values):
    return ";".join(f"{x:.3f}" for x in sorted(values))


def pick_representative(grouped, masses):
    if not masses:
        return "", math.nan
    mass_value = sorted(masses)[0]
    candidates = sorted(grouped[mass_value], key=lambda p: (p["missed_cleavages"], len(p["peptide"])))
    return candidates[0]["peptide"], mass_value


def main():
    ncp = read_fasta(NCP_FAA)
    acv = read_fasta(ACV_FAA)
    missing = []
    for gene, (ncp_id, acv_id, _, _) in TARGETS.items():
        if ncp_id not in ncp:
            missing.append(f"NCP {gene}: {ncp_id}")
        if acv_id not in acv:
            missing.append(f"ACV {gene}: {acv_id}")
    if missing:
        raise SystemExit("Missing expected Prodigal protein IDs:\n  " + "\n  ".join(missing))

    consolidated = []
    peptide_features = []
    summaries = []
    intact_mass_rows = []

    for gene, (ncp_id, acv_id, mutation_type, mechanism) in TARGETS.items():
        ncp_seq, acv_seq = ncp[ncp_id], acv[acv_id]
        ncp_mass, acv_mass = mass_mh(ncp_seq), mass_mh(acv_seq)
        intact_delta = round(acv_mass - ncp_mass, 3)
        if ncp_seq == acv_seq:
            intact_class = "no_protein_sequence_difference"
        elif len(ncp_seq) != len(acv_seq):
            intact_class = "intact_peak_loss"
        else:
            intact_class = "peak_shift"
        intact_note = (
            "source-reported deletion not independently recovered in predicted protein sequence"
            if gene == "oadB" and ncp_seq == acv_seq else
            "actual NCP/ACV Prodigal-predicted protein sequences"
        )
        intact_mass_rows.append({
            "gene": gene, "ncp_prodigal_id": ncp_id, "acv_prodigal_id": acv_id,
            "ncp_MH_Da": ncp_mass, "acv_MH_Da": acv_mass,
            "delta_mass_Da": intact_delta, "feature_class": intact_class,
            "note": intact_note,
        })

        ncp_digest = complete_tryptic_digest(ncp_seq, MAX_MISSED_CLEAVAGES)
        acv_digest = complete_tryptic_digest(acv_seq, MAX_MISSED_CLEAVAGES)
        ncp_grouped = aggregate_by_mass(ncp_digest)
        acv_grouped = aggregate_by_mass(acv_digest)
        ncp_only = set(ncp_grouped) - set(acv_grouped)
        acv_only = set(acv_grouped) - set(ncp_grouped)

        ncp_window = {m for m in ncp_only if PMF_MIN <= m <= PMF_MAX}
        acv_window = {m for m in acv_only if PMF_MIN <= m <= PMF_MAX}
        pmf_eligible = bool(ncp_window or acv_window)

        if ncp_seq == acv_seq:
            pmf_class = "no_protein_sequence_difference"
        elif not pmf_eligible:
            pmf_class = "differential_features_outside_window_or_absent"
        elif mechanism == "cleavage_change":
            pmf_class = "pmf_cleavage_pattern_change"
        elif mechanism == "truncation_pattern":
            pmf_class = "pmf_truncation_pattern"
        else:
            pmf_class = "pmf_peak_shift"

        ncp_rep_peptide, ncp_rep_mass = pick_representative(ncp_grouped, ncp_window)
        acv_rep_peptide, acv_rep_mass = pick_representative(acv_grouped, acv_window)
        simple_pair_delta = math.nan
        site_ncp_peptide = site_acv_peptide = ""
        site_ncp_mass = site_acv_mass = math.nan
        if gene in MUTATION_SITES:
            position, ref_aa, alt_aa = MUTATION_SITES[gene]
            if len(ncp_seq) < position or ncp_seq[position - 1] != ref_aa:
                raise ValueError(f"{gene}: NCP residue mismatch at position {position}; expected {ref_aa}")
            if len(acv_seq) >= position and acv_seq[position - 1] != alt_aa:
                raise ValueError(f"{gene}: ACV residue mismatch at position {position}; expected {alt_aa}")
            ncp_site = site_spanning_peptide(ncp_seq, position)
            acv_site = site_spanning_peptide(acv_seq, position)
            site_ncp_peptide, site_ncp_mass = ncp_site["peptide"], ncp_site["mass_MH_Da"]
            site_acv_peptide, site_acv_mass = acv_site["peptide"], acv_site["mass_MH_Da"]
            if mechanism == "peak_shift":
                # For a simple missense change, these are the directly paired
                # zero-missed-cleavage peptides spanning the same amino-acid site.
                simple_pair_delta = round(site_acv_mass - site_ncp_mass, 3)

        intact_in_window = (
            INTACT_MIN <= ncp_mass <= INTACT_MAX
            and INTACT_MIN <= acv_mass <= INTACT_MAX
        )

        consolidated.append({
            "gene": gene,
            "ncp_prodigal_id": ncp_id,
            "acv_prodigal_id": acv_id,
            "mutation_type": mutation_type,
            "ncp_length": len(ncp_seq),
            "acv_length": len(acv_seq),
            "intact_mass_ncp": ncp_mass,
            "intact_mass_acv": acv_mass,
            "intact_delta": intact_delta,
            "intact_feature": intact_class,
            "intact_in_window": intact_in_window,
            "pmf_ncp_peptide": site_ncp_peptide if gene in MUTATION_SITES else ncp_rep_peptide,
            "pmf_acv_peptide": site_acv_peptide if gene in MUTATION_SITES else acv_rep_peptide,
            "pmf_mass_ncp": site_ncp_mass if gene in MUTATION_SITES else ncp_rep_mass,
            "pmf_mass_acv": site_acv_mass if gene in MUTATION_SITES else acv_rep_mass,
            "pmf_delta": simple_pair_delta,
            "pmf_feature": pmf_class,
            "pmf_in_window": pmf_eligible,
            "pmf_ncp_unique_in_window_masses": len(ncp_window),
            "pmf_acv_unique_in_window_masses": len(acv_window),
            "pmf_ncp_differential_masses_Da": mass_list(ncp_window),
            "pmf_acv_differential_masses_Da": mass_list(acv_window),
            "experimentally_observed": "not available; no matched NCP/ACV MALDI spectra",
        })

        for side, grouped, differential in (
            ("NCP_specific", ncp_grouped, ncp_only),
            ("ACV_specific", acv_grouped, acv_only),
        ):
            for mass_value in sorted(differential):
                records = sorted(grouped[mass_value], key=lambda p: (p["missed_cleavages"], p["start_1based"]))
                peptide_strings = sorted({p["peptide"] for p in records})
                missed_levels = sorted({p["missed_cleavages"] for p in records})
                peptide_features.append({
                    "gene": gene,
                    "side": side,
                    "mass_MH_Da": mass_value,
                    "in_pmf_window": PMF_MIN <= mass_value <= PMF_MAX,
                    "missed_cleavage_levels": ";".join(map(str, missed_levels)),
                    "peptide_sequences": ";".join(peptide_strings),
                    "number_of_peptide_forms_same_mass": len(records),
                    "mutation_mechanism": mechanism,
                })

        summaries.append({
            "gene": gene,
            "mutation_type": mutation_type,
            "mutation_mechanism": mechanism,
            "ncp_length_aa": len(ncp_seq),
            "acv_length_aa": len(acv_seq),
            "protein_sequences_identical": ncp_seq == acv_seq,
            "ncp_differential_mass_count_all": len(ncp_only),
            "acv_differential_mass_count_all": len(acv_only),
            "ncp_differential_mass_count_700_4000": len(ncp_window),
            "acv_differential_mass_count_700_4000": len(acv_window),
            "ncp_differential_masses_700_4000_Da": mass_list(ncp_window),
            "acv_differential_masses_700_4000_Da": mass_list(acv_window),
            "pmf_eligible_700_4000": pmf_eligible,
            "interpretation": (
                "source-reported deletion not represented by a predicted protein sequence difference"
                if gene == "oadB" and ncp_seq == acv_seq else
                "theoretical eligibility only; not experimental detection"
            ),
        })

    con_df = pd.DataFrame(consolidated)
    pep_df = pd.DataFrame(peptide_features)
    sum_df = pd.DataFrame(summaries)

    expected_genes = list(TARGETS)
    if con_df["gene"].tolist() != expected_genes:
        raise RuntimeError("Unexpected gene order or missing gene in consolidated output")
    if len(con_df) != 11:
        raise RuntimeError(f"Expected 11 identity genes, got {len(con_df)}")
    if not bool(con_df.loc[con_df.gene == "oadB", "intact_feature"].iloc[0] == "no_protein_sequence_difference"):
        raise RuntimeError("oadB protein-sequence audit contradicts the expected identical-protein result")

    con_df.to_csv(OUT / "module3a_consolidated_feature_table.csv", index=False)
    pep_df.to_csv(OUT / "module3a_pmf_features.csv", index=False)
    sum_df.to_csv(OUT / "module3a_pmf_gene_summary.csv", index=False)

    # Preserve the 51-gene Module 3A inventory: 11 mutation-bearing entries plus
    # the 40 expression-only state entries, with state directions clearly marked
    # as intensity/state evidence rather than mutation-derived mass features.
    m2_path = ROOT / "data/processed/module2_latent/module2_gene_categories.csv"
    if not m2_path.is_file():
        raise FileNotFoundError(f"Module 2 gene-category table required: {m2_path}")
    m2 = pd.read_csv(m2_path)
    for _, row in m2[m2.category == "expression_only"].iterrows():
        gene = str(row.gene)
        if gene in TARGETS:
            continue
        direction = row.get("protein_dir")
        if not isinstance(direction, str) or direction not in ("up", "down"):
            direction = row.get("transcript_dir")
        if not isinstance(direction, str) or direction not in ("up", "down"):
            continue
        intact_mass_rows.append({
            "gene": gene, "ncp_prodigal_id": "", "acv_prodigal_id": "",
            "ncp_MH_Da": math.nan, "acv_MH_Da": math.nan,
            "delta_mass_Da": math.nan, "feature_class": f"state_{direction}",
            "note": "expression-associated state direction only; mutation-derived mass not modelled",
        })
    pd.DataFrame(intact_mass_rows).to_csv(OUT / "module3a_mass_features.csv", index=False)

    # Retain a clearly delimited list of the two known new-cleavage-site cases.
    cleavage_rows = []
    for gene in ("dcm", "STM4440"):
        sub = pep_df[(pep_df.gene == gene) & pep_df.in_pmf_window]
        for _, row in sub.iterrows():
            cleavage_rows.append({
                "gene": gene,
                "side": row.side,
                "mass_MH_Da": row.mass_MH_Da,
                "change": "differential complete-digest mass feature",
                "in_pmf_window": "in-window",
                "peptide_sequences": row.peptide_sequences,
            })
    pd.DataFrame(cleavage_rows).to_csv(OUT / "module3a_cleavage_changes.csv", index=False)

    report = [
        "MODULE 3A COMPLETE-DIGEST RECOMPUTATION",
        f"Repository: {ROOT}",
        f"NCP proteins: {NCP_FAA}",
        f"ACV proteins: {ACV_FAA}",
        f"Digest: trypsin K/R except before P; 0-{MAX_MISSED_CLEAVAGES} missed cleavages",
        f"PMF window: {PMF_MIN:.0f}-{PMF_MAX:.0f} Da; mass convention monoisotopic [M+H]+",
        "Masses compared to 0.001 Da; isobaric I/L substitutions are not distinct mass features.",
        "Repeated peptide forms with the same mass are collapsed to one mass feature.",
        "No NCP/ACV MALDI spectra were available; all features are theoretical.",
        "",
        f"Intact-window genes: {int(con_df.intact_in_window.sum())}/11",
        f"Complete-digest PMF-eligible genes: {int(con_df.pmf_in_window.sum())}/11",
        "PMF-eligible: " + ", ".join(con_df.loc[con_df.pmf_in_window, "gene"].tolist()),
        "PMF-not-eligible: " + ", ".join(con_df.loc[~con_df.pmf_in_window, "gene"].tolist()),
        "",
        "GENE SUMMARY",
    ]
    for _, row in sum_df.iterrows():
        report.append(
            f"{row.gene}: NCP-specific in-window masses={row.ncp_differential_mass_count_700_4000}; "
            f"ACV-specific in-window masses={row.acv_differential_mass_count_700_4000}; "
            f"eligible={row.pmf_eligible_700_4000}"
        )
    (OUT / "complete_digest_verification_report.txt").write_text("\n".join(report) + "\n")

    print("\n".join(report))
    print("\nWrote:")
    for name in (
        "module3a_consolidated_feature_table.csv",
        "module3a_pmf_features.csv",
        "module3a_pmf_gene_summary.csv",
        "module3a_cleavage_changes.csv",
        "module3a_mass_features.csv",
        "complete_digest_verification_report.txt",
    ):
        print(f"  {OUT / name}")


if __name__ == "__main__":
    main()

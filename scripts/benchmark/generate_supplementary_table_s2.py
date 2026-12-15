#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import csv

from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.enum.section import WD_ORIENT
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

ROOT = Path("/mnt/data/salmonella_twin_corrected")
DATA = ROOT / "data/processed/trackE_benchmark"
OUT = ROOT / "results/tables/corrected"

OUT.mkdir(parents=True, exist_ok=True)

PIPE = pd.read_csv(DATA / "pipeline_benchmark_results.csv")
V2 = pd.read_csv(DATA / "benchmark_v2_results.csv")
V3 = pd.read_csv(DATA / "benchmark_v3_results.csv")
V4 = pd.read_csv(DATA / "benchmark_v4_adducts.csv")
THEO = pd.read_csv(DATA / "theoretical_masses_intact_window.csv")

# Confirm that these are the retained datasets already inspected.
assert len(PIPE) == 21, f"Expected 21 pipeline spectra; found {len(PIPE)}"
assert len(V2) == 15, f"Expected 15 V2 spectra; found {len(V2)}"
assert len(V3) == 15, f"Expected 15 V3 spectra; found {len(V3)}"
assert len(V4) == 15, f"Expected 15 V4 spectra; found {len(V4)}"
assert len(THEO) == 1179, f"Expected 1,179 theoretical masses; found {len(THEO)}"

# Verify that follow-up analyses used matching spectral subsets.
def source_counts(df, column):
    names = df[column].astype(str)
    if "/" in names.iloc[0]:
        groups = names.str.split("/").str[0]
    else:
        groups = df["folder"].astype(str)
    return groups.value_counts().sort_index().to_dict()

print("Pipeline source-folder counts:", source_counts(PIPE, "file"))
print("V2 source-folder counts:", source_counts(V2, "file"))
print("V3 source-folder counts:", source_counts(V3, "file"))
print("V4 source-folder counts:", source_counts(V4, "file"))

def pct(x):
    return f"{100 * x:.2f}%"

def pct_range(series):
    return f"{pct(series.min())}–{pct(series.max())}"

def mean_median(series):
    return f"mean {pct(series.mean())}; median {pct(series.median())}"

best_counts = V4["best_adduct"].value_counts().to_dict()
best_counts_text = "; ".join(
    f"{name}: {best_counts.get(name, 0)}/15"
    for name in ["none", "Na", "K", "2Na", "2K"]
)

pipeline_result = (
    f"n = {len(PIPE)} spectra. Mean recall: {pct(PIPE['recall'].mean())}; "
    f"median: {pct(PIPE['recall'].median())}; range: {pct_range(PIPE['recall'])}. "
    f"Mean precision: {pct(PIPE['precision'].mean())}; "
    f"median: {pct(PIPE['precision'].median())}; "
    f"range: {pct_range(PIPE['precision'])}. "
    f"Mean number of intensity-thresholded bins: "
    f"{PIPE['n_peaks'].mean():.0f}."
)

v2_result = (
    f"n = {len(V2)} spectra. Mean observed matching fraction: "
    f"{pct(V2['observed_recall'].mean())}. "
    f"Mean permuted-null matching fraction: {pct(V2['null_mean'].mean())}; "
    f"mean null SD: {pct(V2['null_std'].mean())}. "
    f"Mean per-spectrum z-score: {V2['z_score'].mean():.2f}."
)

v3_result = (
    f"n = {len(V3)} spectra. Mean matching fraction at ±5 Da: "
    f"{pct(V3['recall_5Da'].mean())}; mean null: "
    f"{pct(V3['null_5Da'].mean())}; mean per-spectrum z-score: "
    f"{V3['z_5Da'].mean():.2f}. "
    f"Mean matching fraction at ±10 Da: {pct(V3['recall_10Da'].mean())}."
)

v4_result = (
    f"n = {len(V4)} spectra. Mean no-adduct matching: "
    f"{pct(V4['base_none'].mean())}; mean best-single-adduct matching: "
    f"{pct(V4['best_score'].mean())}; mean combined-adduct matching: "
    f"{pct(V4['combined'].mean())}. "
    f"Mean permuted-null matching: {pct(V4['null'].mean())}; "
    f"mean per-spectrum z-score: {V4['z'].mean():.2f}. "
    f"Best single-adduct selections: {best_counts_text}."
)

HEADERS = [
    "Benchmark component",
    "Method and parameters",
    "Recorded results",
    "Interpretation and limitations",
]

ROWS = [
    [
        "Dataset and analysis subsets",
        "Published dataset: 472 nontyphoidal Salmonella isolates and 1,414 spectra from three contributing centres; reported mass range 2,000–20,000 Da.",
        "The initial pipeline output contains 21 spectra (seven each from WCGH, ZUCH and SUCH). Follow-up V2–V4 outputs contain the same 15-spectrum subset (five from each folder). The theoretical intact-protein list contains 1,179 masses.",
        "The project analyses are subsets of the published dataset, not analyses of all 1,414 spectra. Deposited metadata examined in this project did not provide usable per-isolate serovar and NCP/ACV H2S phenotype labels."
    ],
    [
        "Initial intensity-threshold pipeline",
        "Monoisotopic NCP protein masses; 2,000–20,000 Da; intensity threshold above 5% of maximum; ±0.5 Da tolerance. Recall measures the fraction of theoretical masses recovered; precision measures the fraction of thresholded spectral bins matched.",
        pipeline_result,
        "This analysis used intensity-thresholded bins rather than local-maxima peak picking. Its precision and recall are not directly comparable with the V2–V4 local-maxima analyses."
    ],
    [
        "V2: monoisotopic local-maxima matching",
        "Local maxima; SNR threshold of 3 × median absolute deviation; up to 200 most intense peaks; monoisotopic theoretical masses; ±0.5 Da matching; permuted theoretical-mass null.",
        v2_result,
        "Observed matching was below the permuted-null mean. This is an exploratory mass-matching comparison, not a diagnostic sensitivity or accuracy estimate."
    ],
    [
        "V3: average-residue-mass matching",
        "Local maxima; SNR threshold of 3 × median absolute deviation; up to 200 peaks; average residue masses; ±5 Da and ±10 Da matching; permuted null at ±5 Da.",
        v3_result,
        "The observed ±5 Da matching fraction was below the permuted-null mean. The matching fraction does not demonstrate successful identification of the NCP or ACV phenotype."
    ],
    [
        "V4: adduct-aware matching",
        "Average-residue theoretical masses expanded using no adduct, Na, K, 2Na and 2K shifts; ±5 Da tolerance; combined-adduct matching compared with a permuted null.",
        v4_result + " The combined null used 5,895 uniformly randomized mass values across the 2,000–20,000 Da interval.",
        "The high null matching fraction reflects saturation caused by the large number of randomized null masses under a ±5 Da tolerance. The observed combined matching fraction was below this null. The 96.23% null value is not diagnostic accuracy or evidence of successful validation."
    ],
    [
        "Overall external-benchmark suitability",
        "Assessment of whether the external dataset could test discrimination between the H2S-positive NCP and H2S-negative ACV states of S. Infantis PA-19/26029.",
        "No NCP-versus-ACV classification result, diagnostic accuracy, sensitivity or specificity was estimated.",
        "The available metadata did not allow spectra to be assigned to the target serovar and H2S phenotype pair. The benchmark therefore neither validates nor invalidates the proposed digital-twin model."
    ],
]

DOCX_OUT = OUT / "Supplementary_Table_S2_External_MALDI_Benchmark.docx"
CSV_OUT = OUT / "Supplementary_Table_S2_External_MALDI_Benchmark.csv"

# Write CSV.
with CSV_OUT.open("w", newline="", encoding="utf-8-sig") as f:
    writer = csv.writer(f)
    writer.writerow(HEADERS)
    writer.writerows(ROWS)

def shade(cell, fill):
    tc_pr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:fill"), fill)
    tc_pr.append(shd)

def set_margins(cell):
    tc_pr = cell._tc.get_or_add_tcPr()
    mar = OxmlElement("w:tcMar")
    for side, value in [
        ("top", 75), ("start", 85), ("bottom", 75), ("end", 85)
    ]:
        node = OxmlElement(f"w:{side}")
        node.set(qn("w:w"), str(value))
        node.set(qn("w:type"), "dxa")
        mar.append(node)
    tc_pr.append(mar)

def set_borders(cell):
    tc_pr = cell._tc.get_or_add_tcPr()
    borders = OxmlElement("w:tcBorders")
    for edge in ("top", "left", "bottom", "right"):
        el = OxmlElement(f"w:{edge}")
        el.set(qn("w:val"), "single")
        el.set(qn("w:sz"), "4")
        el.set(qn("w:color"), "AAB8C4")
        borders.append(el)
    tc_pr.append(borders)

def font(run, size=7.2, bold=False, color="222222"):
    run.font.name = "Times New Roman"
    run.font.size = Pt(size)
    run.bold = bold
    run.font.color.rgb = RGBColor.from_string(color)

# Word document.
doc = Document()
sec = doc.sections[0]
sec.orientation = WD_ORIENT.LANDSCAPE
sec.page_width = Inches(11.69)
sec.page_height = Inches(8.27)
sec.top_margin = Inches(0.38)
sec.bottom_margin = Inches(0.38)
sec.left_margin = Inches(0.38)
sec.right_margin = Inches(0.38)

normal = doc.styles["Normal"]
normal.font.name = "Times New Roman"
normal.font.size = Pt(7.5)
normal.paragraph_format.space_after = Pt(1)

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(2)
r = p.add_run("Supplementary Table S2.")
font(r, 11, True)

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
p.paragraph_format.space_after = Pt(6)
r = p.add_run(
    "External MALDI-TOF MS dataset characteristics and exploratory "
    "mass-matching benchmark results"
)
font(r, 9, True)

table = doc.add_table(rows=1, cols=4)
table.alignment = WD_TABLE_ALIGNMENT.CENTER
table.autofit = False

widths = [1.55, 2.55, 2.75, 3.65]

header = table.rows[0]
tr_pr = header._tr.get_or_add_trPr()
repeat = OxmlElement("w:tblHeader")
repeat.set(qn("w:val"), "true")
tr_pr.append(repeat)

for i, label in enumerate(HEADERS):
    c = header.cells[i]
    c.width = Inches(widths[i])
    c.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
    shade(c, "24476B")
    set_margins(c)
    set_borders(c)
    p = c.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(0)
    r = p.add_run(label)
    font(r, 7.5, True, "FFFFFF")

for ridx, row in enumerate(ROWS):
    cells = table.add_row().cells
    for i, value in enumerate(row):
        c = cells[i]
        c.width = Inches(widths[i])
        c.vertical_alignment = WD_CELL_VERTICAL_ALIGNMENT.CENTER
        set_margins(c)
        set_borders(c)
        if ridx % 2 == 1:
            shade(c, "F1F5F8")
        p = c.paragraphs[0]
        p.paragraph_format.space_after = Pt(0)
        p.paragraph_format.line_spacing = 1.0
        r = p.add_run(value)
        font(r, 7.0, i == 0, "24476B" if i == 0 else "222222")

note = doc.add_paragraph()
note.paragraph_format.space_before = Pt(5)
note.paragraph_format.space_after = Pt(1)
r = note.add_run(
    "Notes: Results are descriptive summaries across the spectra retained "
    "in each analysis. The initial pipeline used 21 spectra; V2–V4 used "
    "15 spectra. These subsets and algorithms differ and should not be "
    "pooled. Permuted-null matching fractions are background comparison "
    "values, not diagnostic performance. The V4 null used 5,895 random "
    "masses uniformly distributed across the 18,000 Da interval. No "
    "external NCP/ACV diagnostic validation was possible."
)
font(r, 7.0)

source = doc.add_paragraph()
source.paragraph_format.space_after = Pt(0)
r = source.add_run(
    "Dataset source: Xia et al. (2026), Zenodo DOI: "
    "10.5281/zenodo.22028741. Benchmark summaries were calculated from "
    "the retained project outputs in data/processed/trackE_benchmark/."
)
font(r, 7.0)

doc.core_properties.title = "Supplementary Table S2 - External MALDI Benchmark"
doc.core_properties.subject = "Exploratory MALDI-TOF MS benchmark"
doc.save(DOCX_OUT)

# Structural and data checks.
check = Document(DOCX_OUT)
assert len(check.tables) == 1
assert len(check.tables[0].rows) == len(ROWS) + 1
assert len(check.tables[0].columns) == 4

csv_check = pd.read_csv(CSV_OUT)
assert len(csv_check) == len(ROWS)
assert list(csv_check.columns) == HEADERS

print("\nSUPPLEMENTARY TABLE S2 GENERATED AND VALIDATED")
print("Pipeline spectra:", len(PIPE))
print("V2 spectra:", len(V2))
print("V3 spectra:", len(V3))
print("V4 spectra:", len(V4))
print("Theoretical masses:", len(THEO))
print("V4 randomized null mass count:", len(THEO) * 5)
print("\nWord file:", DOCX_OUT)
print("CSV file: ", CSV_OUT)
print("Table rows:", len(ROWS))

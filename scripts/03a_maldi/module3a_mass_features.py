#!/usr/bin/env python3
"""Module 3A (v2) — theoretical differential MALDI-TOF mass features.

Mapping: NCBI LT2 GFF3 locus_tag -> protein_id -> sequence.
Mutations from Table 1b (positions relative to LT2 = NCP reference).
Bug fixes vs v1:
  - LT2 mapping via GFF3 (was: regex on UniProt headers; failed)
  - delta=None no longer misclassified as peak_shift
  - 11 mutation-derived features and 40 state-direction features are
    reported as separate, explicitly labelled rows
"""
import re, csv
from pathlib import Path
import pandas as pd

ROOT    = Path("/mnt/data/salmonella_twin")
LT2_DB  = ROOT / "data/reference/lt2/ncbi/ncbi_dataset/data/GCF_000006945.2"
LT2_FAA = LT2_DB / "protein.faa"
LT2_GFF = LT2_DB / "genomic.gff"
M2_CSV  = ROOT / "data/processed/module2_latent/module2_gene_categories.csv"
OUT     = ROOT / "data/processed/module3a_maldi"
OUT.mkdir(parents=True, exist_ok=True)

# --- Monoisotopic residue masses ---------------------------------------------
AA = {
 "G":57.021464,"A":71.037114,"S":87.032028,"P":97.052764,"V":99.068414,
 "T":101.047678,"C":103.009184,"L":113.084064,"I":113.084064,"N":114.042927,
 "D":115.026943,"Q":128.058578,"K":128.094963,"E":129.042593,"M":131.040485,
 "H":137.058912,"F":147.068414,"R":156.101111,"Y":163.063329,"W":186.079313,
}
H2O    = 18.010565
PROTON = 1.007276

def mass_mh(seq):
    seq = seq.rstrip("*")
    unknown = sorted(set(seq) - set(AA))
    if unknown:
        return None, f"non-standard residue(s): {unknown}"
    if not seq:
        return None, "empty sequence"
    return round(sum(AA[a] for a in seq) + H2O + PROTON, 3), "ok"

# --- Table 1b mutations -------------------------------------------------------
# type: missense / stop_gained / frameshift
# For missense: pos, wt, mut.  For truncation: pos unknown from paper.
MUTATIONS = {
 "ompF":    {"lt2":"STM0999","type":"missense","pos":124,"wt":"","mut":"","note":"AA change not reported in Table 1b; SIFT 0.00"},
 "dcm":     {"lt2":"STM1992","type":"missense","pos":253,"wt":"G","mut":"R","note":"Gly->Arg 253"},
 "menD":    {"lt2":"STM2309","type":"stop_gained","pos":None,"wt":"","mut":"","note":"premature stop"},
 "yfeA":    {"lt2":"STM2410","type":"missense","pos":482,"wt":"S","mut":"F","note":"Ser->Phe 482"},
 "ygbD":    {"lt2":"STM2841","type":"missense","pos":301,"wt":"G","mut":"D","note":"Gly->Asp 301"},
 "cysG":    {"lt2":"STM3477","type":"missense","pos":303,"wt":"D","mut":"A","note":"Asp->Ala 303; top hub"},
 "STM4440": {"lt2":"STM4440","type":"missense","pos":22, "wt":"E","mut":"K","note":"Glu->Lys 22"},
 "rimI":    {"lt2":"STM4558","type":"missense","pos":131,"wt":"P","mut":"L","note":"Pro->Leu 131"},
 "sthE":    {"lt2":"STM4591","type":"stop_gained","pos":None,"wt":"","mut":"","note":"premature stop"},
 "oadB":    {"lt2":"STM3351","type":"frameshift","pos":None,"wt":"","mut":"","note":"1-bp del, frameshift"},
 "ccmF":    {"lt2":"STM2249","type":"frameshift","pos":None,"wt":"","mut":"","note":"1-bp del, frameshift"},
}

# --- Parse GFF3 for locus_tag -> protein_id -----------------------------------
locus_to_prot = {}
with open(LT2_GFF) as f:
    for line in f:
        if line.startswith("#") or "\tCDS\t" not in line: continue
        attrs = line.rstrip().split("\t")[8]
        lt_m = re.search(r"locus_tag=([^;]+)", attrs)
        pr_m = re.search(r"protein_id=([^;]+)", attrs)
        if lt_m and pr_m:
            locus_to_prot[lt_m.group(1)] = pr_m.group(1)
print(f"GFF3: {len(locus_to_prot)} locus_tag -> protein_id mappings")

# --- Load LT2 proteins -------------------------------------------------------
def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith(">"):
                if name: seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            else:
                buf.append(line)
        if name: seqs[name] = "".join(buf)
    return seqs

lt2 = read_fasta(LT2_FAA)
print(f"LT2 proteins loaded: {len(lt2)}")

# --- Module 2 table -----------------------------------------------------------
m2 = pd.read_csv(M2_CSV)
m2_dir = {r["gene"]: (r["transcript_dir"] if isinstance(r["transcript_dir"],str) else "",
                      r["protein_dir"]    if isinstance(r["protein_dir"],str)    else "",
                      r["category"])
          for _, r in m2.iterrows()}

# --- Build the 11 mutation-derived rows --------------------------------------
mut_rows = []
for gene, m in MUTATIONS.items():
    prot_id = locus_to_prot.get(m["lt2"])
    if not prot_id or prot_id not in lt2:
        mut_rows.append({"gene":gene, "lt2_id":m["lt2"], "protein_id":"",
                         "wt_MH_Da":None, "mut_MH_Da":None, "delta_mass_Da":None,
                         "feature_class":"unresolved",
                         "note":"locus_tag not in GFF3 or protein not in FASTA"})
        print(f"  [UNRESOLVED] {gene} ({m['lt2']})")
        continue
    wt_seq = lt2[prot_id]
    wt_mass, msg_wt = mass_mh(wt_seq)

    if m["type"] == "missense" and m["wt"] and m["mut"]:
        pos = m["pos"]
        if pos > len(wt_seq):
            mut_rows.append({"gene":gene,"lt2_id":m["lt2"],"protein_id":prot_id,
                             "wt_MH_Da":wt_mass,"mut_MH_Da":None,"delta_mass_Da":None,
                             "feature_class":"position_out_of_range",
                             "note":f"pos {pos} > len {len(wt_seq)}"})
            continue
        observed = wt_seq[pos-1]
        if observed != m["wt"]:
            mut_rows.append({"gene":gene,"lt2_id":m["lt2"],"protein_id":prot_id,
                             "wt_MH_Da":wt_mass,"mut_MH_Da":None,"delta_mass_Da":None,
                             "feature_class":"wt_mismatch",
                             "note":f"expected {m['wt']} at {pos}, got {observed}"})
            print(f"  [WT_MISMATCH] {gene} pos {pos}: expected {m['wt']}, got {observed}")
            continue
        mut_seq = wt_seq[:pos-1] + m["mut"] + wt_seq[pos:]
        mut_mass, msg_mt = mass_mh(mut_seq)
        delta = round(mut_mass - wt_mass, 3) if (mut_mass and wt_mass) else None
        cls = "peak_shift" if (delta is not None and abs(delta) >= 0.5) else "silent_mass"
        mut_rows.append({"gene":gene,"lt2_id":m["lt2"],"protein_id":prot_id,
                         "wt_MH_Da":wt_mass,"mut_MH_Da":mut_mass,"delta_mass_Da":delta,
                         "feature_class":cls,
                         "note":f"{m['wt']}{pos}{m['mut']} ({m['note']})"})
        print(f"  {gene:8s} {m['lt2']:8s} WT={wt_mass} mut={mut_mass} delta={delta:+.3f} {cls}")

    elif m["type"] == "missense":  # ompF: no AA change reported
        mut_rows.append({"gene":gene,"lt2_id":m["lt2"],"protein_id":prot_id,
                         "wt_MH_Da":wt_mass,"mut_MH_Da":None,"delta_mass_Da":0.0,
                         "feature_class":"abundance_only",
                         "note":m["note"]})
        print(f"  {gene:8s} {m['lt2']:8s} WT={wt_mass} (AA change unquantified; abundance-only)")

    else:  # truncation
        mut_rows.append({"gene":gene,"lt2_id":m["lt2"],"protein_id":prot_id,
                         "wt_MH_Da":wt_mass,"mut_MH_Da":None,"delta_mass_Da":None,
                         "feature_class":"wt_peak_loss",
                         "note":f"{m['note']}; mutant mass < WT but truncation position unknown"})
        print(f"  {gene:8s} {m['lt2']:8s} WT={wt_mass} (truncation; WT peak loss)")

# --- 40 state-direction rows (no mass; explicitly labelled) ------------------
state_rows = []
for _, r in m2[m2["category"] == "expression_only"].iterrows():
    gene = r["gene"]
    if gene in MUTATIONS: continue
    t = r["transcript_dir"] if isinstance(r["transcript_dir"], str) else ""
    p = r["protein_dir"]    if isinstance(r["protein_dir"], str)    else ""
    direction = p or t
    if direction not in ("up","down"): continue
    state_rows.append({
        "gene": gene, "lt2_id": "", "protein_id": "",
        "wt_MH_Da": None, "mut_MH_Da": None, "delta_mass_Da": None,
        "feature_class": f"state_{direction}",
        "note": "mass not computed (no LT2 locus tag in Module 2); intensity direction only",
    })

# --- Save ---------------------------------------------------------------------
cols = ["gene","lt2_id","protein_id","wt_MH_Da","mut_MH_Da","delta_mass_Da","feature_class","note"]
df = pd.DataFrame(mut_rows + state_rows, columns=cols)
df.to_csv(OUT / "module3a_mass_features.csv", index=False)

print(f"\nSaved {len(df)} rows ({len(mut_rows)} mutation-derived, {len(state_rows)} state-direction)")
print("\nFeature class summary (mutation-derived only):")
print(pd.DataFrame(mut_rows)["feature_class"].value_counts().to_string())
print("\nFeature class summary (all rows):")
print(df["feature_class"].value_counts().to_string())

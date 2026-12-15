#!/usr/bin/env python3
"""Gene-level state table for Salmonella Infantis NCP/ACV.
Source: Drauch et al. (2025) Food Microbiol 129:104744."""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

OUT = ROOT / "data/processed/module1_omics"
OUT.mkdir(parents=True, exist_ok=True)

mutated = {
    "ompF":   {"lt2":"STM0999","mut":"missense","sift":0.00,"pathway":"Transporters","hub":False,"note":"outer membrane porin; transcript+protein down"},
    "dcm":    {"lt2":"STM1992","mut":"missense","sift":0.00,"pathway":"Nucleic acids metabolism","hub":False,"note":"DNA cytosine methylase"},
    "menD":   {"lt2":"STM2309","mut":"stop_gained","sift":None,"pathway":"Ubiquinone/terpenoid","hub":False,"note":"2-oxoglutarate decarboxylase"},
    "yfeA":   {"lt2":"STM2410","mut":"missense","sift":0.07,"pathway":"Cell membrane/cell wall","hub":False,"note":"diguanylate cyclase/phosphodiesterase"},
    "ygbD":   {"lt2":"STM2841","mut":"missense","sift":0.00,"pathway":"Oxidative phosphorylation","hub":False,"note":"putative oxidoreductase (norW)"},
    "cysG":   {"lt2":"STM3477","mut":"missense","sift":0.00,"pathway":"Sulfur metabolism","hub":True,"note":"siroheme synthase; transcript up, protein down"},
    "STM4440":{"lt2":"STM4440","mut":"missense","sift":None,"pathway":"Hypothetical protein","hub":False,"note":"putative cytoplasmic protein"},
    "rimI":   {"lt2":"STM4558","mut":"missense","sift":0.00,"pathway":"RNA metabolism","hub":False,"note":"ribosomal protein S18 modification"},
    "sthE":   {"lt2":"STM4591","mut":"stop_gained","sift":None,"pathway":"Secretion system","hub":False,"note":"fimbrial subunit; transcript down"},
    "oadB":   {"lt2":"STM3351","mut":"deletion_frameshift","sift":None,"pathway":"Anaerobic respiration","hub":False,"note":"oxaloacetate decarboxylase beta"},
    "ccmF":   {"lt2":"STM2249","mut":"deletion_frameshift","sift":None,"pathway":"Heme metabolism","hub":False,"note":"cytochrome c biogenesis"},
}

state_evidence = {
    "adhE":{"dir":"up","pathway":"Mixed acid fermentation","hub":True,"layer":"both"},
    "putA":{"dir":"down","pathway":"Amino acid metabolism","hub":True,"layer":"transcript"},
    "putP":{"dir":"down","pathway":"Transporters","hub":False,"layer":"transcript"},
    "napA":{"dir":"up","pathway":"Nitrogen metabolism","hub":False,"layer":"both"},
    "narG":{"dir":"up","pathway":"Nitrogen metabolism","hub":False,"layer":"both"},
    "nirB":{"dir":"up","pathway":"Nitrogen metabolism","hub":False,"layer":"both"},
    "fumB":{"dir":"up","pathway":"Anaerobic respiration","hub":False,"layer":"transcript"},
    "hycA":{"dir":"up","pathway":"Mixed acid fermentation","hub":False,"layer":"both"},
    "hycB":{"dir":"up","pathway":"Mixed acid fermentation","hub":False,"layer":"both"},
    "pduA":{"dir":"up","pathway":"Propanoate metabolism","hub":False,"layer":"protein"},
    "pduC":{"dir":"up","pathway":"Propanoate metabolism","hub":False,"layer":"protein"},
    "pduD":{"dir":"up","pathway":"Propanoate metabolism","hub":False,"layer":"protein"},
    "yqhD":{"dir":"up","pathway":"Propanoate metabolism","hub":False,"layer":"protein"},
    "eutB":{"dir":"down","pathway":"Ethanolamine metabolism","hub":False,"layer":"protein"},
    "eutC":{"dir":"down","pathway":"Ethanolamine metabolism","hub":False,"layer":"protein"},
    "eutL":{"dir":"down","pathway":"Ethanolamine metabolism","hub":False,"layer":"protein"},
    "cbiA":{"dir":"up","pathway":"Porphyrin metabolism","hub":False,"layer":"protein"},
    "cbiC":{"dir":"up","pathway":"Porphyrin metabolism","hub":False,"layer":"protein"},
    "cbiD":{"dir":"up","pathway":"Porphyrin metabolism","hub":False,"layer":"protein"},
    "ccmA":{"dir":"up","pathway":"Heme metabolism","hub":False,"layer":"protein"},
    "ccmB":{"dir":"up","pathway":"Heme metabolism","hub":False,"layer":"protein"},
    "ccmC":{"dir":"up","pathway":"Heme metabolism","hub":False,"layer":"protein"},
    "cysP":{"dir":"up","pathway":"Sulfur metabolism","hub":False,"layer":"transcript"},
    "asrA":{"dir":"down","pathway":"Sulfur metabolism","hub":False,"layer":"transcript"},
    "asrB":{"dir":"down","pathway":"Sulfur metabolism","hub":False,"layer":"transcript"},
    "asrC":{"dir":"down","pathway":"Sulfur metabolism","hub":False,"layer":"transcript"},
    "fliC":{"dir":"down","pathway":"Flagellar assembly","hub":False,"layer":"both"},
    "fliB":{"dir":"up","pathway":"Flagellar assembly","hub":False,"layer":"transcript"},
    "hcr":{"dir":"up","pathway":"Oxidative phosphorylation","hub":False,"layer":"transcript"},
    "ndh":{"dir":"up","pathway":"Oxidative phosphorylation","hub":False,"layer":"transcript"},
    "zraP":{"dir":"down","pathway":"Stress response","hub":False,"layer":"transcript"},
    "mutM":{"dir":"up","pathway":"Nucleic acids metabolism","hub":False,"layer":"transcript"},
    "holB":{"dir":"up","pathway":"Nucleic acids metabolism","hub":False,"layer":"transcript"},
    "xseB":{"dir":"up","pathway":"Nucleic acids metabolism","hub":False,"layer":"transcript"},
    "potE":{"dir":"up","pathway":"Polyamines metabolism","hub":False,"layer":"both"},
    "speF":{"dir":"up","pathway":"Polyamines metabolism","hub":False,"layer":"both"},
    "cadB":{"dir":"up","pathway":"Polyamines metabolism","hub":False,"layer":"both"},
    "fis":{"dir":"up","pathway":"Transcription factors","hub":False,"layer":"both"},
    "arcB":{"dir":"up","pathway":"Amino acid metabolism","hub":False,"layer":"protein"},
    "glxR":{"dir":"down","pathway":"Carbohydrate metabolism","hub":False,"layer":"protein"},
}

rows = []
for gene in sorted(set(mutated) | set(state_evidence)):
    row = {
        "gene": gene,
        "lt2_id": mutated.get(gene, {}).get("lt2", ""),
        "mutation_type": mutated.get(gene, {}).get("mut", ""),
        "sift": mutated.get(gene, {}).get("sift", ""),
        "transcript_dir": "",
        "protein_dir": "",
        "pathway": mutated.get(gene, {}).get("pathway") or state_evidence.get(gene, {}).get("pathway", ""),
        "hub": mutated.get(gene, {}).get("hub", False) or state_evidence.get(gene, {}).get("hub", False),
        "note": mutated.get(gene, {}).get("note", ""),
    }
    if gene in state_evidence:
        ev = state_evidence[gene]
        if ev["layer"] in ("transcript", "both"): row["transcript_dir"] = ev["dir"]
        if ev["layer"] in ("protein", "both"): row["protein_dir"] = ev["dir"]
    rows.append(row)

out = OUT / "gene_level_state_table.csv"
with out.open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["gene","lt2_id","mutation_type","sift","transcript_dir","protein_dir","pathway","hub","note"])
    w.writeheader(); w.writerows(rows)

print(f"wrote {len(rows)} genes -> {out}")
print(f"  mutated:             {sum(1 for r in rows if r['mutation_type'])}")
print(f"  transcript-evidenced:{sum(1 for r in rows if r['transcript_dir'])}")
print(f"  protein-evidenced:   {sum(1 for r in rows if r['protein_dir'])}")
print(f"  hubs:                {sum(1 for r in rows if r['hub'])}")

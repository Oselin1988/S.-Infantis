#!/usr/bin/env bash
# Data-access audit for the NCP/ACV Salmonella Infantis study.
# Checks whether raw RNA-seq, proteomics, Raman, and MALDI-TOF data are public.
set -uo pipefail
ROOT=/mnt/data/salmonella_twin
OUT="$ROOT/data/raw/audit"
mkdir -p "$OUT"
TS=$(date +%Y%m%d_%H%M%S)
REPORT="$OUT/audit_${TS}.txt"
exec > >(tee -a "$REPORT") 2>&1

echo "Audit: $(date -Iseconds)"
echo "Report: $REPORT"

# --- 1. RNA-seq in ENA (RNA reads for the 2025 study) -----------------------
echo -e "\n=== [1] RNA-seq / WGS runs under PRJNA1149069 (NCP) and PRJNA1149073 (ACV) ==="
for proj in PRJNA1149069 PRJNA1149073; do
  echo "--- $proj ---"
  url="https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=study_accession=%22${proj}%22&format=tsv&fields=run_accession,library_strategy,library_source,instrument_model,fastq_ftp,read_count"
  curl -sS --http1.1 --retry 3 --retry-all-errors "$url" > "$OUT/ena_${proj}.tsv" || echo "  [error] curl failed"
  lines=$(wc -l < "$OUT/ena_${proj}.tsv" 2>/dev/null || echo 0)
  if [[ $lines -le 1 ]]; then
    echo "  [NONE] no public runs"
  else
    echo "  [FOUND] $((lines-1)) run(s):"
    cut -f1-3 "$OUT/ena_${proj}.tsv" | head -20
  fi
done

# --- 2. PRIDE proteomics search --------------------------------------------
echo -e "\n=== [2] PRIDE proteomics search for Drauch / Salmonella Infantis ==="
curl -sS --http1.1 --retry 3 --retry-all-errors \
  "https://www.ebi.ac.uk/pride/ws/archive/v3/search/projects?keyword=Salmonella%20Infantis&pageSize=20" \
  -o "$OUT/pride_search.json" || echo "  [error] curl failed"
if [[ -s "$OUT/pride_search.json" ]]; then
  python - <<'PY' "$OUT/pride_search.json"
import json, sys
try:
    d = json.load(open(sys.argv[1]))
except Exception as e:
    print(f"  [error] {e}"); sys.exit(0)
items = d.get("_embedded", {}).get("compactProjectList", [])
if not items:
    print("  [NONE] no PRIDE projects matched 'Salmonella Infantis'")
else:
    print(f"  [INFO] {len(items)} project(s):")
    for p in items[:10]:
        print(f"    {p.get('accession')}  {p.get('title','')[:70]}")
        for ref in p.get("references", []) or []:
            doi = ref.get("doi","")
            if "fm.2025" in doi or "104744" in doi:
                print(f"      *** MATCHES Drauch 2025 DOI: {doi}")
PY
fi

# --- 3. Zenodo NTS MALDI dataset (Xia 2026) --------------------------------
echo -e "\n=== [3] Zenodo DOI 10.5281/zenodo.22028741 (NTS MALDI-TOF) ==="
curl -sS --http1.1 --retry 3 --retry-all-errors \
  "https://zenodo.org/api/records/22028741" \
  -o "$OUT/zenodo_22028741.json" || echo "  [error] curl failed"
if [[ -s "$OUT/zenodo_22028741.json" ]]; then
  python - <<'PY' "$OUT/zenodo_22028741.json"
import json, sys
try:
    d = json.load(open(sys.argv[1]))
except Exception as e:
    print(f"  [error] {e}"); sys.exit(0)
meta = d.get("metadata", {})
print(f"  title: {meta.get('title','')[:100]}")
print(f"  access: {d.get('access_right','?')}  license: {meta.get('license',{})}")
files = d.get("files", [])
print(f"  files: {len(files)}")
for f in files[:15]:
    print(f"    {f.get('key')}  {f.get('size')} bytes")
PY
fi

# --- 4. Kamei 2026 mBio supplementary (Raman reference) ---------------------
echo -e "\n=== [4] Kamei 2026 mBio supplementary (Raman reference) ==="
curl -sIL --http1.1 --retry 3 --retry-all-errors \
  "https://doi.org/10.1128/mbio.02004-26" \
  -o "$OUT/kamei_doi_head.txt" || echo "  [error] curl failed"
echo "  DOI resolves to:"
grep -i "^location" "$OUT/kamei_doi_head.txt" | tail -1

echo -e "\n=== AUDIT COMPLETE ==="
echo "Files written to $OUT"

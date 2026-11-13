#!/usr/bin/env bash
# Curation for Salmonella Infantis Diagnostic Identity Digital Twin
# Idempotent: re-running resumes from the last successful stage.
set -euo pipefail
IFS=$'\n\t'

PROJECT_ROOT="/mnt/data/salmonella_twin"
RAW="${PROJECT_ROOT}/data/raw"
REF="${PROJECT_ROOT}/data/reference"
TOOLS="${PROJECT_ROOT}/tools"
LOGS="${PROJECT_ROOT}/logs"

mkdir -p "${RAW}"/{sra/{wgs,rnaseq},ncbi_genomes,raman_ecoli,raman_microbioraman,maldi_reference} \
         "${REF}"/{GPMsDB_data,uniprot,pfam} "${TOOLS}" "${LOGS}"

LOG="${LOGS}/curation_$(date +%Y%m%d_%H%M%S).log"
exec > >(tee -a "${LOG}") 2>&1

banner() { echo; echo "========== $* =========="; echo "free space:"; df -h "${PROJECT_ROOT}" | awk 'NR==2{print "  "$4" available"}'; }
banner "Curation start $(date -Iseconds)"

# -------------------------------------------------------------------------
# Stage 1: conda environment (idempotent)
# -------------------------------------------------------------------------
ENV_NAME="salmonella_twin"
if ! command -v conda >/dev/null 2>&1; then
    echo "[FATAL] conda not found. Install Miniforge or use your existing conda."; exit 1
fi
eval "$(conda shell.bash hook)"
if ! conda env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
    banner "Creating conda env ${ENV_NAME}"
    conda create -y -n "${ENV_NAME}" -c conda-forge -c bioconda \
        python=3.11 sra-tools=3.1.1 entrez-direct ncbi-datasets-cli \
        prodigal diamond hmmer \
        pandas numpy scipy scikit-learn matplotlib jupyterlab
fi
conda activate "${ENV_NAME}"

for t in prefetch fasterq-dump prodigal diamond hmmsearch datasets esearch efetch xtract; do
    command -v "${t}" >/dev/null 2>&1 || { echo "[FATAL] ${t} not on PATH"; exit 1; }
done
echo "[ok] tools verified"

# -------------------------------------------------------------------------
# Stage 2: SRA metadata + FASTQ download
# -------------------------------------------------------------------------
ACC_NCP="SAMN56654848"
ACC_ACV="SAMN56654849"
META="${RAW}/sra/sra_metadata.tsv"

if [[ ! -s "${META}" ]]; then
    banner "Fetching SRA runinfo for ${ACC_NCP} and ${ACC_ACV}"
    : > "${META}"
    for acc in "${ACC_NCP}" "${ACC_ACV}"; do
        esearch -db sra -query "${acc}" \
          | efetch -format runinfo \
          | awk 'NR==1 || NR>1' >> "${META}"
    done
fi

if ! grep -q '^SRR' "${META}"; then
    echo "[FATAL] No SRR accessions returned. Check NCBI connectivity and the BioSample IDs."; exit 1
fi

# Resolve LibraryStrategy column index dynamically
COL=$(head -1 "${META}" | tr ',' '\n' | grep -n '^LibraryStrategy$' | cut -d: -f1)
[[ -n "${COL}" ]] || { echo "[FATAL] LibraryStrategy column not found"; exit 1; }
echo "[ok] LibraryStrategy column index = ${COL}"

awk -F',' -v c="${COL}" 'NR>1 && $c=="WGS"     {print $1}' "${META}" > "${RAW}/sra/wgs_runs.txt"
awk -F',' -v c="${COL}" 'NR>1 && $c=="RNA-Seq" {print $1}' "${META}" > "${RAW}/sra/rnaseq_runs.txt"
echo "[ok] WGS runs: $(wc -l < "${RAW}/sra/wgs_runs.txt")  RNA-Seq runs: $(wc -l < "${RAW}/sra/rnaseq_runs.txt")"

download_runs() {
    local runfile="$1" subdir="$2"
    [[ -s "${runfile}" ]] || { echo "[skip] ${runfile} empty"; return; }
    while IFS= read -r srr; do
        [[ -z "${srr}" ]] && continue
        local out="${RAW}/sra/${subdir}"
        if compgen -G "${out}/${srr}*.fastq*" >/dev/null; then
            echo "[skip] ${srr} already converted"; continue
        fi
        echo "[sra] ${srr}"
        prefetch "${srr}" --output-directory "${out}" --max-size u
        fasterq-dump "${out}/${srr}" --outdir "${out}" --threads 8 --split-files --progress
        rm -f "${out}/${srr}/${srr}.sra"
        rm -rf "${out}/${srr}"
        gzip -f "${out}/${srr}"*.fastq 2>/dev/null || true
    done < "${runfile}"
}
banner "Downloading WGS runs";    download_runs "${RAW}/sra/wgs_runs.txt"    wgs
banner "Downloading RNA-Seq runs"; download_runs "${RAW}/sra/rnaseq_runs.txt" rnaseq

# -------------------------------------------------------------------------
# Stage 3: Genome assemblies (best-effort; WGS reads can be assembled later)
# -------------------------------------------------------------------------
for acc in "${ACC_NCP}" "${ACC_ACV}"; do
    if compgen -G "${RAW}/ncbi_genomes/${acc}*" >/dev/null; then
        echo "[skip] genome for ${acc} already present"; continue
    fi
    banner "Resolving assembly for ${acc}"
    asm=$(esearch -db assembly -query "${acc}" \
          | efetch -format docsum \
          | xtract -pattern DocumentSummary -element AssemblyAccession 2>/dev/null \
          | head -n1 || true)
    if [[ -n "${asm}" ]]; then
        echo "[genome] ${acc} -> ${asm}"
        datasets download genome accession "${asm}" --include genome \
            --filename "${RAW}/ncbi_genomes/${acc}_${asm}.zip" || \
            echo "[WARN] genome download failed for ${asm}"
        [[ -f "${RAW}/ncbi_genomes/${acc}_${asm}.zip" ]] && \
            unzip -o -q "${RAW}/ncbi_genomes/${acc}_${asm}.zip" -d "${RAW}/ncbi_genomes/${acc}_${asm}"
    else
        echo "[WARN] no public assembly found for ${acc}; assemble from WGS reads later"
    fi
done

# -------------------------------------------------------------------------
# Stage 4: GPMsDB-tk + GPMsDB-dbtk
# -------------------------------------------------------------------------
if [[ ! -d "${TOOLS}/GPMsDB-tk" ]]; then
    banner "Cloning GPMsDB-tk"
    git clone --depth 1 https://github.com/ysekig/GPMsDB-tk.git "${TOOLS}/GPMsDB-tk"
    if [[ -f "${TOOLS}/GPMsDB-tk/setup.py" ]]; then
        (cd "${TOOLS}/GPMsDB-tk" && pip install -e . ) || echo "[WARN] GPMsDB-tk install failed; use from clone dir"
    fi
fi
if [[ ! -d "${TOOLS}/GPMsDB-dbtk" ]]; then
    banner "Cloning GPMsDB-dbtk"
    git clone --depth 1 https://github.com/ysekig/GPMsDB-dbtk.git "${TOOLS}/GPMsDB-dbtk"
fi

GPM_DATA="${REF}/GPMsDB_data"
if [[ ! -d "${GPM_DATA}/R01-RS95" ]]; then
    banner "Downloading GPMsDB reference (~7 GB)"
    wget -c "https://zenodo.org/record/8245428/files/R01-RS95.tar.gz" \
         -O "${GPM_DATA}/R01-RS95.tar.gz"
    tar -xzf "${GPM_DATA}/R01-RS95.tar.gz" -C "${GPM_DATA}"
    rm -f "${GPM_DATA}/R01-RS95.tar.gz"   # reclaim ~7 GB
else
    echo "[skip] GPMsDB data already extracted"
fi
export GPMsDB_PATH="${GPM_DATA}"

# -------------------------------------------------------------------------
# Stage 5: E. coli paired Raman-transcriptome (manual placeholder)
# -------------------------------------------------------------------------
ECO="${RAW}/raman_ecoli"
cat > "${ECO}/README_place_files_here.txt" <<'RMEOF'
Place the paired Raman spectra and transcriptome matrices here.

Expected files:
  ecoli_raman_spectra.csv     rows = samples, columns = wavenumbers
  ecoli_transcriptome.csv     rows = samples, columns = genes
  condition_metadata.csv      sample_id, condition, strain

Source: supplementary data of the Raman-transcriptome correspondence paper
(E. coli MG1655 and dcyaA mutant across multiple conditions).
Module 3B cannot run until these files exist.
RMEOF
echo "[info] E. coli Raman training directory ready: ${ECO}"

# -------------------------------------------------------------------------
# Stage 6: MicrobioRaman index (search only; download per-study manually)
# -------------------------------------------------------------------------
MIC="${RAW}/raman_microbioraman"
banner "Querying BioStudies for Salmonella Raman studies"
curl -sS "https://www.ebi.ac.uk/biostudies/api/v1/search?query=Salmonella&collection=MicrobioRaman" \
     -o "${MIC}/salmonella_search.json" || echo "[WARN] BioStudies query failed"
if [[ -s "${MIC}/salmonella_search.json" ]]; then
    python - <<'PY' "${MIC}/salmonella_search.json"
import json, sys
d = json.load(open(sys.argv[1]))
hits = d.get("hits", [])
print(f"[MicrobioRaman] {len(hits)} hits for Salmonella")
for h in hits[:20]:
    print("  ", h.get("accession"), "-", h.get("title"))
PY
fi

banner "Curation complete $(date -Iseconds)"
echo "Log: ${LOG}"
echo "Next: verify ${RAW}/sra/sra_metadata.tsv, then start Module 1."

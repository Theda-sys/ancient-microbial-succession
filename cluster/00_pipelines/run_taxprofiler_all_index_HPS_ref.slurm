#!/bin/bash
#SBATCH -J taxprofiler
#SBATCH -o logs/taxprofiler_allfastp%j.out
#SBATCH -e logs/taxprofiler_allfastp%j.err
#SBATCH -t 3-00:00:00
#SBATCH -c 8
#SBATCH --mem=48G

# Fail fast and show unset vars
set -euo pipefail

# Workdir
cd /fast/AG_Forslund/shared/Theda/Ancient
echo "[$(date)] Host: $(hostname)"
echo "PWD: $(pwd)"
echo "SLURM_JOB_ID: ${SLURM_JOB_ID:-NA}"

# ---- Apptainer cache/tmp env (unchanged) ----
source .configs/env_taxprofiler.sh

# ---- Nextflow via conda (unchanged) ----
NF="conda run --no-capture-output -n nf-driver nextflow"
echo "NF path: $(conda run -n nf-driver --no-capture-output which nextflow || echo 'NOT FOUND')"
echo "Java:    $(conda run -n nf-driver --no-capture-output bash -lc 'java -version' 2>&1 | head -n1 || true)"

# ---- Inputs (unchanged) ----
PIPE_SRC="nf-core/taxprofiler"
PIPE_REV="1.2.4"                 # keep version pin for reproducibility
INPUT_SHEET="samplesheet.csv"
DB_SHEET="databases.csv"

# ---- Host removal with Human + Stickleback + PhiX ----
# We point to your already-tagged FASTA (human|, stickleback|, phix| in headers).
HOST_FASTA="/fast/AG_Forslund/shared/Theda/Ancient/refs/human_stickleback_phiX.tagged.fasta"
[[ -s "${HOST_FASTA}" ]] || { echo "[ERR] Host FASTA not found or empty: ${HOST_FASTA}"; exit 1; }

# Ensure .fai exists (harmless if already there); taxprofiler can faidx, but this avoids re-work.
if [[ ! -s "${HOST_FASTA}.fai" ]]; then
  echo "[i] Indexing host FASTA with samtools faidx..."
  samtools faidx "${HOST_FASTA}"
fi

# Pass host removal flags to the pipeline
HOST_FLAGS="--perform_shortread_hostremoval --hostremoval_reference ${HOST_FASTA} --save_hostremoval_index"

# ---- Kraken2 / Bracken (unchanged) ----
BRACKEN_FLAG=""  # leave empty unless you add a Bracken DB row
# BRACKEN_FLAG="--run_bracken"

# ---- Taxpasta taxonomy dir (IMPORTANT CHANGE) ----
# Why: Your earlier failure was because the Taxpasta process looked for 'taxdump/nodes.dmp' INSIDE its work dir.
#      Pointing directly to the shared Kraken2 taxonomy folder avoids copying and path confusion.
#      This folder MUST contain at least names.dmp and nodes.dmp (merged.dmp is optional).
TAXDUMP_DIR="/fast/AG_Forslund/shared/kraken2_db"
[[ -s "${TAXDUMP_DIR}/names.dmp" && -s "${TAXDUMP_DIR}/nodes.dmp" ]] || { echo "[ERR] names.dmp/nodes.dmp missing in ${TAXDUMP_DIR}"; exit 1; }
TAXPASTA_FLAGS="--run_profile_standardisation --taxpasta_taxonomy_dir ${TAXDUMP_DIR}"

# Create output/log dirs
mkdir -p logs results_ancient

# ---- Resume support (unchanged logic) ----
# If you want to resume into an existing OUTDIR, export RESUME_FROM=that_outdir BEFORE sbatch.
RESUME_FROM="${RESUME_FROM:-}"
if [[ -n "${RESUME_FROM}" ]]; then
  echo "[WARN] RESUME_FROM=${RESUME_FROM} requested."
  OUTDIR="${RESUME_FROM}"
  RESUME_FLAG="-resume"
  JOBTAG="resume_$(date +%Y%m%d_%H%M%S)"
else
  JOBTAG=${SLURM_JOB_ID:-$(date +%Y%m%d_%H%M%S)}
  OUTDIR="results_ancient/taxprofiler_v${PIPE_REV}_${JOBTAG}"
  RESUME_FLAG=""
  echo "[INFO] Fresh run: OUTDIR=${OUTDIR}"
fi

REPORT="results_ancient/nf_report_${JOBTAG}.html"
TRACE="results_ancient/nf_trace_${JOBTAG}.txt"
TIMELINE="results_ancient/nf_timeline_${JOBTAG}.html"

# Convenience symlink to latest
ln -sfn "${OUTDIR}" results_ancient/taxprofiler_latest

# ---- Run taxprofiler ----
$NF run "${PIPE_SRC}" \
  -r "${PIPE_REV}" \
  -profile mdc_slurm_apptainer \
  -c taxprofiler_slurm_apptainer.config \
  --input "${INPUT_SHEET}" \
  --databases "${DB_SHEET}" \
  --outdir "${OUTDIR}" \
  --run_kraken2 ${BRACKEN_FLAG} ${HOST_FLAGS} \
  ${TAXPASTA_FLAGS} \
  --perform_shortread_qc \
  --shortread_qc_tool fastp \
  --shortread_qc_minlength 20 \
  --save_preprocessed_reads \
  --save_analysis_ready_fastqs \
  -work-dir work/taxprofiler_v${PIPE_REV} \
  ${RESUME_FLAG} \
  -with-report   "${REPORT}" \
  -with-trace    "${TRACE}" \
  -with-timeline "${TIMELINE}"

# ---- Log run to index CSV ----
INDEX_FILE="results_ancient/run_index.csv"
DATESTAMP=$(date +"%Y-%m-%d %H:%M:%S")

# >>> CHANGE HERE (the “quick fix”) <<<
# Why: 'nextflow info … -r 1.2.4' throws "Unknown option: -r" on some builds.
#      We therefore call 'nextflow info' WITHOUT '-r', parse the pulled Revision if present,
#      and FALL BACK to the pinned PIPE_REV (1.2.4) to avoid errors.
COMMIT_HASH=$($NF info nf-core/taxprofiler 2>/dev/null | awk '/Revision/ {print $2}' | head -n1 || true)
COMMIT_HASH=${COMMIT_HASH:-$PIPE_REV}

if [[ ! -f "$INDEX_FILE" ]]; then
  echo "date,slurm_jobid,outdir,symlink_latest,pipeline_revision" > "$INDEX_FILE"
fi

LATEST_ABS="$(readlink -f results_ancient/taxprofiler_latest || echo results_ancient/taxprofiler_latest)"
echo "${DATESTAMP},${SLURM_JOB_ID:-NA},${OUTDIR},${LATEST_ABS},${COMMIT_HASH}" >> "$INDEX_FILE"

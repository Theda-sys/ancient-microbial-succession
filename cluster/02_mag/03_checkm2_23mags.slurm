#!/usr/bin/env bash
# =============================================================================
# 03_checkm2_23mags — CheckM2 on the 23 ancient MAGs
# Jossavannet ancient 23 MAGs  (ISMECOMMUN-D-26-00666, revision)
#
# PURPOSE
#   Produce the CheckM2 completeness and contamination values that GenBank
#   asks for, and that the manuscript Methods already claim were produced.
#
# WHY THIS IS NEEDED
#   nf-core/mag was given --checkm2_db but was never given the switch that
#   actually enables CheckM2 (run_checkm2 / binqc_tool). Providing the database
#   alone does not run the tool. A find over the whole run directory returned
#   only *_DASTool_summary.tsv files and no CheckM2 output, which is consistent
#   with that.
#   Every completeness number in the manuscript and in Supplementary Tables
#   S13 and S20A is therefore a DAS Tool single-copy-gene score
#   (SCG_completeness / SCG_redundancy), not CheckM2. DAS Tool computes those
#   itself. They are a real metric, just not the one the Methods name and not
#   the one GenBank screens on.
#   It does not change any sequence, bin, or earlier result. It reads the 23
#   FASTAs and writes one quality_report.tsv.
# =============================================================================

#SBATCH --job-name=checkm2_mag23
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH --output=/fast/AG_Forslund/shared/Theda/Ancient/meta_assam/logs/%x.%j.out
#SBATCH --error=/fast/AG_Forslund/shared/Theda/Ancient/meta_assam/logs/%x.%j.err

set -euo pipefail
export LC_ALL=C

# =============================================================================
# EDIT HERE — every path and setting used below lives in this block
# =============================================================================

## Directory holding the MAG FASTAs. This is the all-49 collection written by
## your own collect_all49_mags_from_dastool.sh (OUTDIR, line 6), and it is the
## same directory gtdb_all49.slurm classified. Files are named by BIN name with
## extension .fa - which is exactly the identifier the manifest and every
## verification check already use, so no renaming is needed anywhere.
## Running all 49 rather than only the 23 also gives CheckM2 numbers for the
## full set, which the revision needs for the 49 -> 26 -> 23 filtering story.
RUN_BASE="/fast/AG_Forslund/shared/Theda/Ancient/results_ancient/mag_tierB_megahit_ancient_chunks_pimped_20260127"
FASTA_DIR="${RUN_BASE}/gdtb_all49/genomes"

## Where the report goes. Sits beside gdtb_all49/classify_full, matching the
## layout your gtdb_all49.slurm already uses. Created if absent.
OUT_DIR="${RUN_BASE}/gdtb_all49/checkm2"

## CheckM2 database — path taken verbatim from your nf-core/mag script, line 31
CHECKM2_DB="/fast/home/t/tbartol/databases/CheckM2_database/uniref100.KO.1.dmnd"

## How CheckM2 becomes available in this shell. Pick ONE, delete the others.
## Run this first to see what you have:
##   command -v checkm2; conda env list; ls /fast/AG_Forslund/shared/Theda/containers/
## Confirmed from your `conda env list` (2026-11-17): the env is checkm2_env.
## CONDA_SH is the same path your nf-core/mag script sources at line 50.
ACTIVATE_MODE="conda"                      # "conda" | "apptainer" | "module" | "path"
CONDA_SH="/fast/home/t/tbartol/miniforge3/etc/profile.d/conda.sh"
CONDA_ENV="checkm2_env"                    # from your conda env list
APPTAINER_IMG=""                           # unused with ACTIVATE_MODE=conda
MODULE_NAME=""                             # unused with ACTIVATE_MODE=conda

FASTA_EXT="fa"                             # collect script writes .fa, not .fasta
N_EXPECTED=49                              # the all-49 collection; 23 are selected later in R
THREADS="${SLURM_CPUS_PER_TASK:-16}"

## Temp directory for DIAMOND. The node default is far too small - run
## 3941000 died here with "Insufficient disk space in temp directory
## (need at least 500MB free)" after successfully calling genes in all 49
## bins. /fast/AG_Forslund/temp is the location your nf-core/mag script
## already uses for TMPDIR (line 38), and /fast had 141T free (2026-10-01).
TMP_DIR="/fast/AG_Forslund/temp/tbartol_checkm2/tmp"
MIN_TMP_GB=20                              # refuse to start with less free than this

# =============================================================================
# 0. Guards — fail loudly and early, before any compute is spent
# =============================================================================
if [[ ! -d "${FASTA_DIR}" ]]; then
  echo "[FATAL] FASTA_DIR does not exist: ${FASTA_DIR}" >&2
  exit 1
fi

N_FOUND=$(find "${FASTA_DIR}" -maxdepth 1 -name "*.${FASTA_EXT}" | wc -l)
if [[ "${N_FOUND}" -ne "${N_EXPECTED}" ]]; then
  echo "[FATAL] Found ${N_FOUND} *.${FASTA_EXT} files in ${FASTA_DIR}, expected ${N_EXPECTED}." >&2
  echo "        Do not proceed on a partial set. If the count is genuinely not 49," >&2
  echo "        change N_EXPECTED in the EDIT HERE block rather than removing this guard," >&2
  echo "        and say so, because the 49 -> 26 -> 23 counts are reported in the paper." >&2
  exit 1
fi

if [[ ! -f "${CHECKM2_DB}" ]]; then
  echo "[FATAL] CheckM2 database not found: ${CHECKM2_DB}" >&2
  exit 1
fi

mkdir -p "${OUT_DIR}" "${TMP_DIR}"

## Point every temp variable DIAMOND and python might consult at /fast.
## Exporting TMPDIR is the part that actually matters - CheckM2 uses
## tempfile.mkdtemp(), which honours it.
export TMPDIR="${TMP_DIR}"
export TMP="${TMP_DIR}"
export TEMP="${TMP_DIR}"

TMP_AVAIL_GB=$(df -BG --output=avail "${TMP_DIR}" 2>/dev/null | tail -1 | tr -dc '0-9')
if [[ -z "${TMP_AVAIL_GB}" ]]; then
  echo "[WARN] Could not read free space on ${TMP_DIR}; continuing." >&2
elif [[ "${TMP_AVAIL_GB}" -lt "${MIN_TMP_GB}" ]]; then
  echo "[FATAL] Only ${TMP_AVAIL_GB}G free on ${TMP_DIR}, need ${MIN_TMP_GB}G." >&2
  echo "        This is what killed job 3941000. Pick a TMP_DIR with space." >&2
  exit 1
fi

# =============================================================================
# 1. Make CheckM2 available
# =============================================================================
case "${ACTIVATE_MODE}" in
  conda)
    [[ -f "${CONDA_SH}" ]] || { echo "[FATAL] conda.sh not found: ${CONDA_SH}" >&2; exit 1; }
    # shellcheck disable=SC1090
    source "${CONDA_SH}"
    conda activate "${CONDA_ENV}"
    CHECKM2_CMD="checkm2"
    ;;
  apptainer)
    [[ -f "${APPTAINER_IMG}" ]] || { echo "[FATAL] APPTAINER_IMG not set or missing." >&2; exit 1; }
    CHECKM2_CMD="apptainer exec --bind /fast ${APPTAINER_IMG} checkm2"
    ;;
  module)
    [[ -n "${MODULE_NAME}" ]] || { echo "[FATAL] MODULE_NAME not set." >&2; exit 1; }
    module load "${MODULE_NAME}"
    CHECKM2_CMD="checkm2"
    ;;
  path)
    CHECKM2_CMD="checkm2"
    ;;
  *)
    echo "[FATAL] Unknown ACTIVATE_MODE: ${ACTIVATE_MODE}" >&2; exit 1 ;;
esac

if ! ${CHECKM2_CMD} --version >/dev/null 2>&1; then
  echo "[FATAL] checkm2 is not runnable with ACTIVATE_MODE=${ACTIVATE_MODE}." >&2
  echo "        Check what you have:" >&2
  echo "          command -v checkm2" >&2
  echo "          conda env list" >&2
  echo "          ls /fast/AG_Forslund/shared/Theda/containers/" >&2
  exit 1
fi

# =============================================================================
# 2. Report settings actually used
# =============================================================================
echo "============================================================="
echo "SETTINGS USED"
echo "============================================================="
echo "  FASTA_DIR     : ${FASTA_DIR}"
echo "  files found   : ${N_FOUND} *.${FASTA_EXT}"
echo "  OUT_DIR       : ${OUT_DIR}"
echo "  CHECKM2_DB    : ${CHECKM2_DB}"
echo "  ACTIVATE_MODE : ${ACTIVATE_MODE}"
echo "  THREADS       : ${THREADS}"
echo "  TMPDIR        : ${TMPDIR} (${TMP_AVAIL_GB:-?}G free)"
echo "  checkm2       : $(${CHECKM2_CMD} --version 2>&1 | head -1)"
echo "  host          : $(hostname)"
echo "  started       : $(date -Is)"
echo

# =============================================================================
# 3. Run CheckM2
# =============================================================================
## Pass --tmpdir too, but only if this CheckM2 build has the flag. Exporting
## TMPDIR above is the belt; this is the braces.
TMPDIR_FLAG=()
if ${CHECKM2_CMD} predict --help 2>&1 | grep -q -- "--tmpdir"; then
  TMPDIR_FLAG=(--tmpdir "${TMP_DIR}")
  echo "[INFO] CheckM2 supports --tmpdir; passing it explicitly."
else
  echo "[INFO] CheckM2 has no --tmpdir flag; relying on exported TMPDIR."
fi

${CHECKM2_CMD} predict \
  --input "${FASTA_DIR}" \
  --extension ".${FASTA_EXT}" \
  --output-directory "${OUT_DIR}" \
  --database_path "${CHECKM2_DB}" \
  --threads "${THREADS}" \
  "${TMPDIR_FLAG[@]}" \
  --force

# =============================================================================
# 4. Confirm the output and show it
# =============================================================================
REPORT="${OUT_DIR}/quality_report.tsv"
if [[ ! -s "${REPORT}" ]]; then
  echo "[FATAL] No quality_report.tsv written to ${OUT_DIR}" >&2
  exit 1
fi

N_ROWS=$(( $(wc -l < "${REPORT}") - 1 ))
echo
echo "============================================================="
echo "RESULT"
echo "============================================================="
echo "  report : ${REPORT}"
echo "  genomes scored : ${N_ROWS} (expected ${N_EXPECTED})"
if [[ "${N_ROWS}" -ne "${N_EXPECTED}" ]]; then
  echo "  WARNING: row count does not match the number of input FASTAs." >&2
fi
echo
echo "--- Completeness and Contamination, sorted by completeness ---"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){h[$i]=i}; next}
            {printf "%-24s %8s %8s\n", $h["Name"], $h["Completeness"], $h["Contamination"]}' \
  "${REPORT}" | sort -k2 -n
echo
echo "  finished : $(date -Is)"
echo
echo "NEXT: copy ${REPORT} to the Mac, into"
echo "  claudi_vault/ISME_communication/ncbi_resubmission/"
echo "then rerun 01_build_manifest.R so the manifest carries CheckM2 numbers"
echo "alongside the DAS Tool SCG numbers. The 'Name' column holds the bin name,"
echo "which joins directly onto the manifest's 'bin' column - no renaming."

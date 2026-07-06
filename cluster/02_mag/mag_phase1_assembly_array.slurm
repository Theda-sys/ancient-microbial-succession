#!/usr/bin/env bash
#SBATCH --job-name=mag_p1_asm
#SBATCH --output=/fast/AG_Forslund/shared/Theda/Ancient/meta_assam/logs/%x.%A_%a.out
#SBATCH --error=/fast/AG_Forslund/shared/Theda/Ancient/meta_assam/logs/%x.%A_%a.err
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=7-00:00:00
#SBATCH --ntasks=1
#SBATCH --array=0-3   # adjust to number of mag_part_*.csv chunks

set -euo pipefail

# --- Initialize Conda explicitly ---
if [[ -f "/fast/home/t/tbartol/miniforge3/etc/profile.d/conda.sh" ]]; then
  source /fast/home/t/tbartol/miniforge3/etc/profile.d/conda.sh
elif [[ -f "$HOME/miniconda3/etc/profile.d/conda.sh" ]]; then
  source "$HOME/miniconda3/etc/profile.d/conda.sh"
else
  echo "[FATAL] Conda initialization script not found" >&2
  exit 1
fi
conda activate nf-driver || { echo "[FATAL] Failed to activate Conda environment 'nf-driver'" >&2; exit 1; }

# --- Source environment setup ---
if [[ -f "/fast/AG_Forslund/shared/Theda/Ancient/meta_assam/env/setup_nfcore_mag.sh" ]]; then
  source /fast/AG_Forslund/shared/Theda/Ancient/meta_assam/env/setup_nfcore_mag.sh
else
  echo "[FATAL] setup_nfcore_mag.sh not found at /fast/AG_Forslund/shared/Theda/Ancient/meta_assam/env/setup_nfcore_mag.sh" >&2
  exit 1
fi

# --- Check PROJECT variable ---
if [[ -z "$PROJECT" ]]; then
  echo "[WARN] PROJECT variable not set in setup_nfcore_mag.sh. Setting fallback." >&2
  export PROJECT="/fast/AG_Forslund/shared/Theda/Ancient"
fi

# --- Paths & references ---
CHUNK_DIR="$PROJECT/meta_assam/sheets/chunks"   # mag_part_XX.csv (contains column 'group')
HOST="$PROJECT/refs/human_stickleback_phiX.tagged.fasta"
PHIX="$PROJECT/refs/phix.fa"

# --- Check CHUNK_DIR and input files ---
if [[ ! -d "$CHUNK_DIR" ]]; then
  echo "[FATAL] CHUNK_DIR $CHUNK_DIR does not exist" >&2
  exit 1
fi
mapfile -d '' FILES < <(find "$CHUNK_DIR" -maxdepth 1 -name 'mag_part_*.csv' -print0 | sort -z)
if [[ ${#FILES[@]} -eq 0 ]]; then
  echo "[FATAL] No mag_part_*.csv files found in $CHUNK_DIR" >&2
  exit 1
fi

# --- Ensure dirs exist (idempotent) ---
mkdir -p "$PROJECT/meta_assam/logs" "$PROJECT/.containers" "$PROJECT/.nextflow" \
         "$APPTAINER_TMPDIR" "$NXF_SCRATCH"

# --- Pick chunk by array index ---
IDX="${SLURM_ARRAY_TASK_ID:-}"
if [[ -z "$IDX" ]]; then
  echo "[FATAL] SLURM_ARRAY_TASK_ID not set. Ensure job is run as SLURM array" >&2
  exit 1
fi
if (( IDX >= ${#FILES[@]} )); then
  echo "[INFO] No chunk for index $IDX"; exit 0
fi
SHEET="${FILES[$IDX]}"
BASENAME=$(basename "$SHEET" .csv)

# --- Per-chunk NXF_HOME & run dir (avoid locks) ---
export NXF_HOME="$PROJECT/.nextflow/p1_${BASENAME}"
mkdir -p "$NXF_HOME"

RUNDIR="/fast/AG_Forslund/temp/tbartol_mag/runs/p1_${BASENAME}_${SLURM_JOB_ID:-$$}"
mkdir -p "$RUNDIR"
cd "$RUNDIR"

# --- Outputs per chunk ---
OUTDIR="$PROJECT/results_ancient/mag_phase1_${BASENAME}"
WORKDIR="$PROJECT/work_mag_phase1_${BASENAME}"
mkdir -p "$OUTDIR" "$WORKDIR"

echo "[INFO] Phase 1: $SHEET -> $OUTDIR"
echo "[INFO] NXF_HOME: $NXF_HOME"
echo "[INFO] RUNDIR  : $RUNDIR"

# --- Nextflow: aDNA + MEGAHIT assembly only; skip bin/tax/anno/reports ---
nextflow run nf-core/mag -r 5.0.0 \
  --input "$SHEET" \
  --outdir "$OUTDIR" \
  --host_fasta "$HOST" \
  --phix_reference "$PHIX" \
  --save_hostremoved_reads \
  --ancient_dna \
  --pydamage_accuracy 0.5 \
  --freebayes_min_basequality 20 \
  --freebayes_minallelefreq 0.33 \
  --skip_variant_calling \
  --bcftools_view_high_variant_quality 30 \
  --bcftools_view_medium_variant_quality 20 \
  --bcftools_view_minimal_allelesupport 1 \
  --assembler 'megahit' \
  --skip_binning \
  --skip_gtdbtk \
  --skip_bin_qc \
  --skip_quast_bins \
  --skip_prokka \
  --skip_multiqc \
  -profile standard \
  -c "$PROJECT/meta_assam/configs/nextflow_slurm_singularity_nf25safe.config" \
  -c "$PROJECT/meta_assam/configs/mag_resources.config" \
  -with-report   "$OUTDIR/pipeline_report.html" \
  -with-trace    "$OUTDIR/pipeline_trace.txt" \
  -with-timeline "$OUTDIR/pipeline_timeline.html" \
  -work-dir "$WORKDIR" \
  -resume

# --- Safe cleanup after success ---
# Remove work dir to prevent quota buildup only if pipeline completes successfully
if [ $? -eq 0 ]; then
  echo "[INFO] Job succeeded; cleaning work dir: $WORKDIR"
  rm -rf "$WORKDIR" || true
fi
# Remove apptainer temps (>2h old)
find "$APPTAINER_TMPDIR" -maxdepth 1 -type d -name 'apptainer-*' -mmin +120 -exec rm -rf {} + 2>/dev/null || true
# Remove run dir (outputs in $OUTDIR)
rm -rf "$RUNDIR" 2>/dev/null || true
# Clean Apptainer cache
APPTAINER_CACHEDIR="$PROJECT/.containers"
apptainer cache clean --force --type all || true

#!/bin/bash
#SBATCH -J fastp_merge_heavy
#SBATCH -o /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/fastp_merge_heavy_%A_%a.out
#SBATCH -e /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/fastp_merge_heavy_%A_%a.err
#SBATCH -t 04:00:00
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH --gres=localtmp:50G

set -euo pipefail
IFS=$'\n\t'
export LC_ALL=C

BASE=/fast/AG_Forslund/shared/Theda/Ancient
COMPMAP_V3=$BASE/compmap_v3

SAMPLESHEET=$BASE/compmap_v2/lists/samplesheet_map_comp.csv
MERGED_DIR=$COMPMAP_V3/merged_fastqs
LOGDIR=$COMPMAP_V3/logs

CONDA_EXACT="/fast/home/t/tbartol/miniforge3/bin/conda"
ENV_NAME="kraktools"

CPU="${SLURM_CPUS_PER_TASK:-8}"

MIN_OVERLAP=11
OVERLAP_MISMATCH_PCT=20
MIN_LENGTH=30

mkdir -p "$MERGED_DIR" "$LOGDIR"

if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  LINE=$((SLURM_ARRAY_TASK_ID + 2))
else
  LINE="${1:-2}"
fi

IFS=',' read -r SAMPLE R1 R2 < <(awk -F',' -v L="$LINE" 'NR==L {print}' "$SAMPLESHEET")

if [[ -z "${SAMPLE:-}" || "$SAMPLE" == "sample" ]]; then
  echo "[ERR] Invalid sample line $LINE" >&2
  exit 1
fi

OUT_SAMPLE_DIR="$MERGED_DIR/$SAMPLE"
mkdir -p "$OUT_SAMPLE_DIR"

MERGED_OUT="$OUT_SAMPLE_DIR/${SAMPLE}.merged.fq.gz"
UNMERGED_R1="$OUT_SAMPLE_DIR/${SAMPLE}.unmerged_R1.fq.gz"
UNMERGED_R2="$OUT_SAMPLE_DIR/${SAMPLE}.unmerged_R2.fq.gz"
JSON_OUT="$OUT_SAMPLE_DIR/${SAMPLE}.fastp_merge.json"
HTML_OUT="$OUT_SAMPLE_DIR/${SAMPLE}.fastp_merge.html"

if [[ -f "$OUT_SAMPLE_DIR/.merged_done" ]]; then
  echo "[i] Skipping $SAMPLE (marker exists)"
  exit 0
fi

[[ -s "$R1" ]] || { echo "[ERR] R1 missing or empty: $R1"; exit 2; }
[[ -s "$R2" ]] || { echo "[ERR] R2 missing or empty: $R2"; exit 2; }

eval "$(${CONDA_EXACT} shell.bash hook)"
conda activate "$ENV_NAME"

command -v fastp >/dev/null 2>&1 || {
  echo "[ERR] fastp not found in env $ENV_NAME"
  exit 3
}

FASTP_VER=$(fastp --version 2>&1 | head -1)
echo "[i] fastp version: $FASTP_VER"
echo "[i] SAMPLE=$SAMPLE"
echo "[i] R1=$R1"
echo "[i] R2=$R2"

fastp \
  --in1 "$R1" \
  --in2 "$R2" \
  --merge \
  --merged_out "$MERGED_OUT" \
  --out1 "$UNMERGED_R1" \
  --out2 "$UNMERGED_R2" \
  --overlap_len_require "$MIN_OVERLAP" \
  --overlap_diff_percent_limit "$OVERLAP_MISMATCH_PCT" \
  --disable_adapter_trimming \
  --disable_quality_filtering \
  --length_required "$MIN_LENGTH" \
  --thread "$CPU" \
  --json "$JSON_OUT" \
  --html "$HTML_OUT" \
  2>&1 | tee "$OUT_SAMPLE_DIR/${SAMPLE}.fastp_merge.stderr.log"

[[ -s "$MERGED_OUT" ]] || { echo "[ERR] Merged output empty: $MERGED_OUT"; exit 4; }
[[ -s "$JSON_OUT"  ]] || { echo "[ERR] JSON output empty:   $JSON_OUT";  exit 5; }

touch "$OUT_SAMPLE_DIR/.merged_done"
echo "[DONE] $SAMPLE"

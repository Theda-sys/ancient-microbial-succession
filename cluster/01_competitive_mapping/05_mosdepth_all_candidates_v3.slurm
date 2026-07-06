#!/bin/bash
#SBATCH -J mosdepth_v3
#SBATCH -o /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/mosdepth_%A_%a.out
#SBATCH -e /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/mosdepth_%A_%a.err
#SBATCH -t 01:00:00
#SBATCH -c 4
#SBATCH --mem=8G

# ============================================================
# mosdepth_all_candidates_v3.slurm
# CHANGES from v2: paths only (v3 BAM list, v3 output dir)
# ============================================================

set -euo pipefail

BASE=/fast/AG_Forslund/shared/Theda/Ancient/compmap_v3
OUTDIR="${BASE}/mosdepth_candidates"
BAMLIST="${BASE}/lists/auth_bam_list.tsv"

mkdir -p "$OUTDIR"

IDX="${SLURM_ARRAY_TASK_ID:-1}"
LINE_NUM=$((IDX + 1))  # skip header
LINE=$(awk -v i="$LINE_NUM" 'NR==i' "$BAMLIST")
[[ -z "$LINE" ]] && { echo "[i] No entry at line $LINE_NUM"; exit 0; }

SAMPLE=$(echo "$LINE" | cut -f1)
TAXID=$(echo  "$LINE" | cut -f2)
BAM=$(echo    "$LINE" | cut -f3)

PREFIX="${OUTDIR}/${SAMPLE}_${TAXID}"
[[ -f "${PREFIX}.mosdepth.summary.txt" && "${FORCE:-0}" != "1" ]] && { echo "[i] Already done"; exit 0; }

eval "$(/fast/home/t/tbartol/miniforge3/bin/conda shell.bash hook)" || true
conda activate kraktools 2>/dev/null || true

mosdepth --threads 4 "$PREFIX" "$BAM"

echo "[DONE] ${SAMPLE}_${TAXID}"

#!/bin/bash
#SBATCH -J auth_remap_v3
#SBATCH -o /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/auth_remap_%A_%a.out
#SBATCH -e /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/auth_remap_%A_%a.err
#SBATCH -t 04:00:00
#SBATCH -c 4
#SBATCH --mem=16G

# ============================================================
# auth_remap_per_taxon_v3.slurm  (FILTERED candidates version)
#
# Maps merged reads to single-taxon reference per candidate
# sample×taxid pair with strict authentication thresholds.
#
# CHANGES from v2:
#  [FIX] Uses MERGED fastq (not unmerged R1/R2) — fixes
#        double-counting bug carried over from v2 auth_remap
#  [CHG] bowtie2: -U merged_fq (not -1/-2)
#  [CHG] Removed --no-mixed --no-discordant (PE-only flags)
#  [CHG] Input: auth_remap_candidates_v3_filtered.tsv
#        (4 target taxa + pairs with >=10 comp_map reads)
#  [CHG] Output to compmap_v3/auth_remap/
#  [ADD] SE-mode dedup on the authenticated BAM (v2 had no dedup)
#
# UNCHANGED from v2:
#  - MAPQ>=30, NM<=2 (edit distance <3)
#    Matches Guinet et al. 2025 Cell: "reads with mapping
#    quality >= 30 and edit distance < 3"
#  - Reuses v2's refs_top3_per_genus/*/bt2/ indices (same genomes)
#
# Submit:
#   N=$(($(wc -l < lists/auth_remap_candidates_v3_filtered.tsv) - 1))
#   sbatch --array=1-${N}%20 scripts/03_auth_remap_per_taxon_v3.slurm
# ============================================================

set -euo pipefail
IFS=$'\n\t'
export LC_ALL=C

# ── PATHS ─────────────────────────────────────────────────
BASE=/fast/AG_Forslund/shared/Theda/Ancient
V2="${BASE}/compmap_v2"
V3="${BASE}/compmap_v3"

# CHANGED: filtered candidates file
CANDIDATES="${V3}/lists/auth_remap_candidates_v3_filtered.tsv"

# Resolve sample → merged fastq path
MERGED_SHEET="${V3}/lists/samplesheet_map_comp_merged.csv"

# Reuse v2's per-taxid reference indices (same genomes)
REFROOT="${V2}/refs_top3_per_genus"

# v3 outputs
OUTROOT="${V3}/auth_remap"
LOGDIR="${V3}/logs"

# ── PARAMETERS ────────────────────────────────────────────
MAPQ=30
NM_MAX=2
CPU="${SLURM_CPUS_PER_TASK:-4}"

# ── CONDA ─────────────────────────────────────────────────
CONDA_EXACT=/fast/home/t/tbartol/miniforge3/bin/conda
ENV_NAME=kraktools
eval "$(${CONDA_EXACT} shell.bash hook)" || true
conda activate "$ENV_NAME" >/dev/null 2>&1 || { echo "[ERR] conda activate failed"; exit 1; }

mkdir -p "$OUTROOT" "$LOGDIR"

# ── SELECT CANDIDATE ──────────────────────────────────────
# Candidates file: sample<TAB>taxid<TAB>comp_reads<TAB>tier
# Header on line 1, data starts line 2. Array task N → line N+1.
IDX="${SLURM_ARRAY_TASK_ID:-1}"
LINE=$(awk -v i="$IDX" 'NR==(i+1){print; exit}' "$CANDIDATES")

[[ -z "$LINE" ]] && { echo "[INFO] No data at index $IDX"; exit 0; }

sample=$(echo "$LINE" | cut -f1)
taxid=$(echo  "$LINE" | cut -f2)
comp_reads=$(echo "$LINE" | cut -f3)
tier=$(echo "$LINE" | cut -f4)

echo "[i] =============================="
echo "[i] Sample:     $sample"
echo "[i] TaxID:      $taxid"
echo "[i] Comp reads: $comp_reads"
echo "[i] Tier:       $tier"
echo "[i] =============================="

# ── RESOLVE MERGED FASTQ ──────────────────────────────────
MERGED_FQ=$(awk -F',' -v s="$sample" '$1==s {print $2}' "$MERGED_SHEET")
if [[ -z "$MERGED_FQ" || ! -s "$MERGED_FQ" ]]; then
  echo "[ERR] Merged fastq not found for $sample" >&2
  exit 1
fi

REF="${REFROOT}/${taxid}/ref.fa"
IDX_BT2="${REFROOT}/${taxid}/bt2/${taxid}"

OUTDIR="${OUTROOT}/${sample}/${taxid}"
mkdir -p "$OUTDIR"

BAM_OUT="${OUTDIR}/${sample}.${taxid}.auth.bam"

# Idempotency — skip if already done
if [[ -f "${BAM_OUT}.bai" && -s "$BAM_OUT" && "${FORCE:-0}" != "1" ]]; then
  echo "[i] Already done — skipping (use FORCE=1 to override)"
  exit 0
fi

# ── SANITY CHECKS ─────────────────────────────────────────
[[ ! -s "$REF" ]] && { echo "[ERR] Reference missing: $REF" >&2; exit 2; }
[[ ! -f "${IDX_BT2}.1.bt2" && ! -f "${IDX_BT2}.1.bt2l" ]] && {
  echo "[ERR] BT2 index missing: ${IDX_BT2}" >&2; exit 3; }

# ── AUTH REMAP (SE MODE) ──────────────────────────────────
echo "[i] Remapping ${sample} -> taxid ${taxid}"
echo "[i] Parameters: MAPQ>=${MAPQ}, NM<=${NM_MAX} (edit distance <3)"
echo "[i] Input: $MERGED_FQ"

TMP_BAM="${OUTDIR}/${sample}.${taxid}.tmp.bam"

bowtie2 \
  --very-sensitive \
  -x "$IDX_BT2" \
  -U "$MERGED_FQ" \
  -p "$CPU" \
  2> "${LOGDIR}/${sample}.${taxid}.auth_bt2.log" \
| samtools view -b -q "$MAPQ" -F 4 - \
| samtools view -h - \
| awk -v NM_MAX="$NM_MAX" '
    BEGIN{FS=OFS="\t"}
    /^@/ {print; next}
    {
      nm=-1
      for(i=12;i<=NF;i++) if($i~/^NM:i:/){split($i,a,":"); nm=a[3]; break}
      if(nm>=0 && nm<=NM_MAX) print
    }' \
| samtools view -b - \
| samtools sort -@ "$CPU" -o "$TMP_BAM" -

# ── DEDUPLICATION (SE MODE) — NEW in v3 ───────────────────
DEDUP_BAM="${OUTDIR}/${sample}.${taxid}.dedup.bam"
if ! samtools markdup -r -@ "$CPU" "$TMP_BAM" "$DEDUP_BAM"; then
  echo "[WARN] markdup failed — using pre-dedup BAM" >&2
  cp "$TMP_BAM" "$DEDUP_BAM"
fi

mv "$DEDUP_BAM" "$BAM_OUT"
rm -f "$TMP_BAM"
samtools index "$BAM_OUT"

# ── QUICK STATS ───────────────────────────────────────────
n_reads=$(samtools view -c "$BAM_OUT" 2>/dev/null || echo 0)
echo "[i] Auth mapped reads (dedup'd, MAPQ>=${MAPQ}, NM<=${NM_MAX}): $n_reads"
echo "[i] Retention rate: $(awk -v a=$n_reads -v b=$comp_reads 'BEGIN{if(b>0) printf "%.1f%%", 100*a/b; else print "NA"}') of comp_map reads"
echo "[DONE] ${sample} ${taxid} -> $BAM_OUT"

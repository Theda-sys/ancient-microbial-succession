#!/bin/bash
#SBATCH -J comp_map_v3
#SBATCH -o /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/comp_map_%A_%a.out
#SBATCH -e /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/comp_map_%A_%a.err
#SBATCH -t 08:00:00
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH --gres=localtmp:150G

# ============================================================
# comp_map_per_sample_v3.slurm
#
# SE-mode competitive mapping on fastp-merged reads (aDNA-aware).
# Adapted from compmap_v2/scripts/02_comp_map_per_sample_v2.slurm
#
# KEY CHANGES vs v2 (all marked # CHANGED):
#  - Input: single merged fastq (not R1/R2)
#  - bowtie2: -U instead of -1/-2; remove --no-mixed --no-discordant
#  - Dedup: SE-mode markdup (no fixmate needed)
#  - Read count sanity check simplified (just merged fq line count)
#  - Reuses v2's combined refs and bowtie2 indices (same genomes)
#
# UNCHANGED:
#  - MAPQ>=25, NM<=5, MAX_READ_LEN=150
#  - EVENNESS_MIN_PCT=55, MIN_READS_PER_TAXID=50
#  - Per-taxid splitting and evenness computation
#  - All paths/conda env/tool assumptions
# ============================================================

set -euo pipefail
IFS=$'\n\t'
export LC_ALL=C

# ── PATHS ─────────────────────────────────────────────────
BASE=/fast/AG_Forslund/shared/Theda/Ancient
V2="${BASE}/compmap_v2"   # for shared refs and bt2 indices
V3="${BASE}/compmap_v3"   # for outputs

# CHANGED: new samplesheet with merged fastq paths
SAMPLESHEET="${V3}/lists/samplesheet_map_comp_merged.csv"

# Reuse v2's combined refs + bowtie2 indices (same taxids, same genomes)
BT2_ROOT="${V2}/bowtie2combined"
COMBINED_REFS_DIR="${V2}/combined_refs"

# v3 outputs go here
OUTROOT="${V3}/bam_bt2/competitive"
LOGDIR="${V3}/logs"
TMPROOT_BASE="${SLURM_TMPDIR:-${V3}/tmp}"

CONDA_EXACT="/fast/home/t/tbartol/miniforge3/bin/conda"
ENV_NAME="kraktools"
CPU="${SLURM_CPUS_PER_TASK:-8}"

# ── PARAMETERS (same as v2 — thresholds tuned to sediment aDNA) ──
MAPQ_MIN=25
NM_MAX=5
MAX_READ_LEN=150
EVENNESS_MIN_PCT=55
MIN_READS_PER_TAXID=50
WINSIZE=100
COV_THRESH=0.01
DECOY_TAXIDS="9606"

mkdir -p "$OUTROOT" "$LOGDIR" "$TMPROOT_BASE" || true

# ── HELPER: read CSV samplesheet line ─────────────────────
# CHANGED: 2-column CSV (sample,merged_fq) instead of 3-column
_read_sample_line() {
  local L="$1"
  awk -F',' -v L="$L" 'NR==L {
    gsub(/^[ \t]+|[ \t]+$/, "", $1)
    gsub(/^[ \t]+|[ \t]+$/, "", $2)
    print $1 "\t" $2
  }' "$SAMPLESHEET" || true
}

# ── ARRAY INDEX ───────────────────────────────────────────
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  LINE=$SLURM_ARRAY_TASK_ID
else
  LINE=${1:-2}
fi

# Skip header row robustly
MAX_LOOK=10; tries=0
while true; do
  # CHANGED: now reads 2 fields instead of 3
  IFS=$'\t' read -r SAMPLE MERGED_FQ < <(_read_sample_line "$LINE")
  if [[ -z "${SAMPLE:-}" || -z "${MERGED_FQ:-}" || "${SAMPLE,,}" == "sample" ]]; then
    LINE=$(( LINE + 1 )); tries=$(( tries + 1 ))
    if (( tries >= MAX_LOOK )); then
      echo "[ERR] No valid sample found near line $LINE in $SAMPLESHEET" >&2; exit 2
    fi
    continue
  fi
  break
done

echo "[i] =============================="
echo "[i] SAMPLE: $SAMPLE  (line $LINE)"
echo "[i] MERGED_FQ: $MERGED_FQ"
echo "[i] =============================="

OUTDIR_SAMPLE="${OUTROOT}/${SAMPLE}"
mkdir -p "$OUTDIR_SAMPLE"

# Skip if already done
if [[ -f "${OUTDIR_SAMPLE}/.competitive_done" && "${FORCE:-0}" != "1" ]]; then
  echo "[i] Skipping $SAMPLE — already done (.competitive_done exists)"
  exit 0
fi

# ── INPUT CHECKS ──────────────────────────────────────────
[[ ! -s "$MERGED_FQ" ]] && { echo "[ERR] Merged FASTQ missing: $MERGED_FQ" >&2; exit 4; }

BT2IDX="${BT2_ROOT}/${SAMPLE}/combined"
[[ ! -f "${BT2IDX}.1.bt2" && ! -f "${BT2IDX}.1.bt2l" ]] && {
  echo "[ERR] Bowtie2 index missing at ${BT2IDX}" >&2; exit 3; }

MAP_FILE="${COMBINED_REFS_DIR}/${SAMPLE}/contig_taxid.map.tsv"
REF_FA="${COMBINED_REFS_DIR}/${SAMPLE}/combined.fa"
[[ ! -s "$MAP_FILE" || ! -s "$REF_FA" ]] && {
  echo "[ERR] combined.fa or contig_taxid.map.tsv missing for $SAMPLE" >&2; exit 3; }

# ── TMP SETUP ─────────────────────────────────────────────
SAMPLE_TMP="${TMPROOT_BASE}/comp_map_${SLURM_JOB_ID:-manual}_${SAMPLE}"
mkdir -p "$SAMPLE_TMP"
trap 'rc=$?; if [[ $rc -ne 0 ]]; then echo "[ERR] Preserving tmp: $SAMPLE_TMP"; else rm -rf "$SAMPLE_TMP" || true; fi; exit $rc' EXIT

TMP_BAM="${SAMPLE_TMP}/${SAMPLE}.coordsorted.bam"
DEDUP_BAM="${SAMPLE_TMP}/${SAMPLE}.dedup.bam"
FILTERED_BAM="${SAMPLE_TMP}/${SAMPLE}.filtered.bam"
IDXSTATS="${SAMPLE_TMP}/${SAMPLE}.idxstats.tsv"
TARGET_BED="${OUTDIR_SAMPLE}/${SAMPLE}.target_contigs.bed"
FINAL_BAM="${OUTDIR_SAMPLE}/${SAMPLE}.competitive.sorted.bam"
REPORT="${OUTDIR_SAMPLE}/${SAMPLE}.comp_report.tsv"
TAXID_REPORT="${OUTDIR_SAMPLE}/${SAMPLE}.taxid_report.tsv"
TMPERR="${LOGDIR}/${SAMPLE}.bowtie2.log"

# ── INPUT READ COUNT (SE: just count lines/4) ─────────────
# CHANGED: no more paired-count mismatch check, just log the merged read count
echo "[i] Counting merged input reads..."
MERGED_READ_COUNT=$(zcat "$MERGED_FQ" | awk 'END{print NR/4}')
echo "[i] Merged reads: $MERGED_READ_COUNT"
[[ "$MERGED_READ_COUNT" -eq 0 ]] && { echo "[ERR] Empty merged fastq" >&2; exit 5; }

# ── CONDA + TOOL CHECKS ───────────────────────────────────
if [[ -x "$CONDA_EXACT" ]]; then
  eval "$(${CONDA_EXACT} shell.bash hook)" || true
  conda activate "$ENV_NAME" >/dev/null 2>&1 || \
    echo "[WARN] conda activate failed; ensure tools in PATH" >&2
fi
for cmd in bowtie2 samtools awk; do
  command -v "$cmd" >/dev/null 2>&1 || { echo "[ERR] Missing tool: $cmd" >&2; exit 1; }
done
echo "[i] bowtie2: $(bowtie2 --version 2>&1 | head -1)"
echo "[i] samtools: $(samtools --version 2>&1 | head -1)"

# ── STEP 1: COMPETITIVE MAPPING (SE MODE) ─────────────────
# CHANGED: -U for single-end merged reads (not -1/-2)
# CHANGED: removed --no-mixed --no-discordant (PE-only flags)
# --very-sensitive: maximises sensitivity for short aDNA reads (unchanged)
echo "[i] Competitive mapping (SE mode)..."
set -o pipefail
bowtie2 --very-sensitive \
  -x "$BT2IDX" \
  -U "$MERGED_FQ" \
  -p "$CPU" \
  2> "$TMPERR" \
| samtools view -b -F 4 - \
| samtools sort -@ "$CPU" -o "$TMP_BAM" -
rc=$?
set +o pipefail
[[ $rc -ne 0 ]] && { echo "[ERR] Mapping failed (rc=$rc)" >&2; exit 8; }

if [[ ! -s "$TMP_BAM" ]]; then
  echo "[WARN] No mapped reads for $SAMPLE"
  echo -e "sample\ttotal_mapped\tnote" > "$REPORT"
  echo -e "${SAMPLE}\t0\tNO_READS" >> "$REPORT"
  touch "${OUTDIR_SAMPLE}/.empty"
  exit 0
fi
samtools index "$TMP_BAM"

# ── STEP 2: DEDUPLICATION (SE MODE) ───────────────────────
# CHANGED: SE-mode dedup — no namesort/fixmate needed
# samtools markdup works directly on coord-sorted BAM for SE reads.
# Uses 5' coordinate + strand as dedup key (standard for SE aDNA).
echo "[i] Deduplication (SE mode)..."
if ! samtools markdup -r -@ "$CPU" "$TMP_BAM" "$DEDUP_BAM"; then
  echo "[WARN] markdup failed — using pre-dedup BAM" >&2
  cp "$TMP_BAM" "$DEDUP_BAM"
fi
samtools index -@ "$CPU" "$DEDUP_BAM"

ALL_MAPPED=$(samtools view -c "$DEDUP_BAM" 2>/dev/null || echo 0)
echo "[i] Reads after dedup: $ALL_MAPPED"
[[ "$ALL_MAPPED" -eq 0 ]] && {
  echo "[WARN] No reads after dedup"
  echo -e "sample\ttotal_mapped\tnote" > "$REPORT"
  echo -e "${SAMPLE}\t0\tNO_READS_AFTER_DEDUP" >> "$REPORT"
  touch "${OUTDIR_SAMPLE}/.empty"; exit 0; }

# ── STEP 3: IDXSTATS + DECOY COUNT ────────────────────────
samtools idxstats "$DEDUP_BAM" > "$IDXSTATS"
MAP_DECOY=$(awk -v DF="$DECOY_TAXIDS" '
  BEGIN{n=split(DF,d,","); s=0}
  $3>0 { for(i=1;i<=n;i++) if(index($1,d[i]"|")==1){ s+=$3; break } }
  END{print s+0}' "$IDXSTATS")
echo "[i] Decoy reads: $MAP_DECOY"

# ── STEP 4: QUALITY FILTERS (POST-DEDUP) ──────────────────
# Thresholds unchanged from v2:
#   MAPQ>=25, NM<=5, len<=150
# These are still appropriate for merged aDNA reads (typical length 40-80 bp).
echo "[i] Applying filters: MAPQ>=${MAPQ_MIN}, NM<=${NM_MAX}, len<=${MAX_READ_LEN}"
samtools view -h "$DEDUP_BAM" | \
  awk -v NM_MAX="$NM_MAX" -v MAX_LEN="$MAX_READ_LEN" -v MAPQ_MIN="$MAPQ_MIN" '
    BEGIN{FS=OFS="\t"}
    /^@/ {print; next}
    {
      if($5 < MAPQ_MIN) next
      if(length($10) > MAX_LEN) next
      nm=-1
      for(i=12;i<=NF;i++) if($i~/^NM:i:/){split($i,a,":"); nm=a[3]; break}
      if(nm>=0 && nm<=NM_MAX) print
    }' | samtools view -b -@ "$CPU" -o "$FILTERED_BAM" -
samtools index -@ "$CPU" "$FILTERED_BAM" || true

FILTERED_COUNT=$(samtools view -c "$FILTERED_BAM" 2>/dev/null || echo 0)
echo "[i] Reads after quality filters: $FILTERED_COUNT"
[[ "$FILTERED_COUNT" -eq 0 ]] && {
  echo "[WARN] No reads after filtering"
  echo -e "sample\ttotal_mapped\tfiltered_mapped\tnote" > "$REPORT"
  echo -e "${SAMPLE}\t${ALL_MAPPED}\t0\tNO_READS_AFTER_FILTERS" >> "$REPORT"
  touch "${OUTDIR_SAMPLE}/.empty"; exit 0; }

# ── STEP 5: EXTRACT TARGET CONTIGS ────────────────────────
# UNCHANGED from v2
awk -v DF="$DECOY_TAXIDS" '
  BEGIN{n=split(DF,d,",")}
  $3>0 {
    skip=0
    for(i=1;i<=n;i++) if(index($1,d[i]"|")==1){ skip=1; break }
    if(!skip) printf("%s\t0\t%s\n", $1, $2)
  }' "$IDXSTATS" | sort -u > "$TARGET_BED"

[[ ! -s "$TARGET_BED" ]] && {
  echo "[WARN] No target contigs for $SAMPLE"
  echo -e "sample\ttotal_mapped\tdecoy_mapped\tnote" > "$REPORT"
  echo -e "${SAMPLE}\t${ALL_MAPPED}\t${MAP_DECOY}\tNO_TARGETS" >> "$REPORT"
  touch "${OUTDIR_SAMPLE}/.no_targets"; exit 0; }

samtools view -@ "$CPU" -b -L "$TARGET_BED" -o "$FINAL_BAM" "$FILTERED_BAM"
samtools index -@ "$CPU" "$FINAL_BAM"
FINAL_COUNT=$(samtools view -c "$FINAL_BAM" 2>/dev/null || echo 0)
echo "[i] Reads on target contigs: $FINAL_COUNT"
samtools flagstat "$FINAL_BAM" > "${OUTDIR_SAMPLE}/${SAMPLE}.flagstat.txt" || true

# ── STEP 6: SPLIT BY TAXID + EVENNESS ─────────────────────
# UNCHANGED from v2
echo "[i] Splitting by taxid and computing evenness..."
echo -e "sample\ttaxid\treads\tevenness_pct\tmean_read_len\tpass_evenness\tnote" > "$TAXID_REPORT"

TAXIDS=$(awk -v DT="$DECOY_TAXIDS" '
  BEGIN{split(DT,d,",")}
  { skip=0; for(i in d){ if($2==d[i]){skip=1; break} }
    if(!skip) tid[$2]=1 }
  END{for(t in tid) print t}' "$MAP_FILE" | sort -u)

compute_evenness() {
  local bam="$1"; local winsize="$2"; local cov_thresh="$3"
  samtools index "$bam" >/dev/null 2>&1 || true
  samtools depth -a "$bam" 2>/dev/null | \
    awk -v W="$winsize" -v T="$cov_thresh" '
      { win=int(($2-1)/W); key=$1","win
        if(!(key in mx) || $3>mx[key]) mx[key]=$3
        win_set[key]=1 }
      END{ tot=0; pass=0
           for(w in win_set){ tot++; if(mx[w]>=T) pass++ }
           if(tot==0) print "0"
           else printf("%.2f\n", pass/tot*100) }'
}

for taxid in $TAXIDS; do
  CONTIG_LIST="${SAMPLE_TMP}/${SAMPLE}.${taxid}.contigs.txt"
  awk -v t="$taxid" '$2==t{print $1}' "$MAP_FILE" > "$CONTIG_LIST"
  [[ ! -s "$CONTIG_LIST" ]] && { rm -f "$CONTIG_LIST"; continue; }

  TAXID_BED="${SAMPLE_TMP}/${SAMPLE}.${taxid}.bed"
  while IFS= read -r contig; do
    len=$(awk -v c="$contig" '$1==c{print $2}' "$IDXSTATS")
    [[ -n "$len" && "$len" -gt 0 ]] && echo -e "${contig}\t0\t${len}"
  done < "$CONTIG_LIST" > "$TAXID_BED"
  [[ ! -s "$TAXID_BED" ]] && { rm -f "$CONTIG_LIST" "$TAXID_BED"; continue; }

  TAXID_BAM="${OUTDIR_SAMPLE}/${SAMPLE}.${taxid}.bam"
  samtools view -@ "$CPU" -b -L "$TAXID_BED" -o "$TAXID_BAM" "$FINAL_BAM" || true
  [[ -s "$TAXID_BAM" ]] && samtools index -@ "$CPU" "$TAXID_BAM" || true

  n_reads=$(samtools view -c "$TAXID_BAM" 2>/dev/null || echo 0)
  if [[ "$n_reads" -lt "$MIN_READS_PER_TAXID" ]]; then
    echo -e "${SAMPLE}\t${taxid}\t${n_reads}\tNA\tNA\tFALSE\tTOO_FEW_READS" >> "$TAXID_REPORT"
    rm -f "$CONTIG_LIST" "$TAXID_BED"; continue
  fi

  even_pct=$(compute_evenness "$TAXID_BAM" "$WINSIZE" "$COV_THRESH")
  mean_len=$(samtools view "$TAXID_BAM" 2>/dev/null | \
    awk '{s+=length($10); n++} END{if(n>0) printf("%.1f",s/n); else print "0"}')

  even_int=$(printf "%.0f" "$even_pct" 2>/dev/null || echo 0)
  pass_evenness="FALSE"
  [[ "$even_int" -ge "$EVENNESS_MIN_PCT" ]] && pass_evenness="TRUE"

  echo -e "${SAMPLE}\t${taxid}\t${n_reads}\t${even_pct}\t${mean_len}\t${pass_evenness}\tOK" \
    >> "$TAXID_REPORT"
  rm -f "$CONTIG_LIST" "$TAXID_BED"
done

# ── STEP 7: SUMMARY ───────────────────────────────────────
# UNCHANGED from v2
pct_decoy="NA"
[[ "$ALL_MAPPED" -gt 0 ]] && \
  pct_decoy=$(awk -v d="$MAP_DECOY" -v t="$ALL_MAPPED" 'BEGIN{printf("%.2f",d/t*100)}')

echo -e "sample\ttotal_mapped\ttarget_mapped\tdecoy_mapped\tpct_decoy\tbt2_index" > "$REPORT"
echo -e "${SAMPLE}\t${ALL_MAPPED}\t${FINAL_COUNT}\t${MAP_DECOY}\t${pct_decoy}\t${BT2IDX}" >> "$REPORT"

touch "${OUTDIR_SAMPLE}/.competitive_done"
echo "[DONE] $SAMPLE"
exit 0

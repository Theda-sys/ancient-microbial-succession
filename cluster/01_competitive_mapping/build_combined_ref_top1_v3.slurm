#!/bin/bash
#SBATCH -J build_combined_ref
#SBATCH -o /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/build_combined_ref_%A_%a.out
#SBATCH -e /fast/AG_Forslund/shared/Theda/Ancient/compmap_v3/logs/build_combined_ref_%A_%a.err
#SBATCH -t 06:00:00
#SBATCH -c 16
#SBATCH --mem=128G

# ============================================================
# build_combined_ref_top1_v3.slurm
#
# INPUT: lists/samplesheet_top1_per_genus.tsv
#   Format (NO header, tab-separated):
#     sample<TAB>taxid1,taxid2,taxid3,...
#
# Run as SLURM array:
#   N=$(wc -l < lists/samplesheet_top1_per_genus.tsv)
#   sbatch --array=1-${N} scripts/build_combined_ref_top1_v3.slurm
# ============================================================

set -euo pipefail
export LC_ALL=C

# ── PATHS ──────────────────────────────────────────────────
V3=/fast/AG_Forslund/shared/Theda/Ancient/compmap_v3
OLD_NEW=/fast/AG_Forslund/shared/Theda/Ancient/authentication_additional/new_approach
V2=/fast/AG_Forslund/shared/Theda/Ancient/compmap_v2

SAMPLES_SHORTLIST="${V3}/lists/samplesheet_top1_per_genus.tsv"
REFDIR="${V2}/refs_top3_per_genus"
HOST_FA="${OLD_NEW}/refs_host/host_phix.fa"
OUTROOT="${V3}/combined_refs"
BT2ROOT="${V3}/bowtie2combined"
LOGDIR="${V3}/logs"
TMPROOT="${SLURM_TMPDIR:-${V3}/tmp/build_combined}"

AWK=/usr/bin/awk
GREP=/usr/bin/grep
BOWTIE2BUILD=$(command -v bowtie2-build 2>/dev/null || \
  echo "/fast/home/t/tbartol/miniforge3/envs/kraktools/bin/bowtie2-build")

CPU="${SLURM_CPUS_PER_TASK:-16}"

mkdir -p "$OUTROOT" "$BT2ROOT" "$LOGDIR" "$TMPROOT"

# ── CONDA ──────────────────────────────────────────────────
CONDA_EXACT=/fast/home/t/tbartol/miniforge3/bin/conda
ENV_NAME=kraktools
eval "$(${CONDA_EXACT} shell.bash hook)" || true
conda activate "$ENV_NAME" >/dev/null 2>&1 || { echo "[ERR] conda activate failed"; exit 1; }

# ── GET SAMPLE FOR THIS ARRAY JOB ──────────────────────────
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  LINE=$SLURM_ARRAY_TASK_ID
else
  LINE=${1:-1}
fi

SAMPLE=$("$AWK" -F'\t' -v L="$LINE" 'NR==L{print $1}' "$SAMPLES_SHORTLIST")
TAXID_CSV=$("$AWK" -F'\t' -v L="$LINE" 'NR==L{print $2}' "$SAMPLES_SHORTLIST")

if [[ -z "$SAMPLE" || -z "$TAXID_CSV" ]]; then
  echo "[ERR] Empty SAMPLE or TAXID list for line $LINE in $SAMPLES_SHORTLIST" >&2
  exit 2
fi

echo "[i] $(date -Is) Building combined ref for sample: $SAMPLE"

OUTDIR="${OUTROOT}/${SAMPLE}"
BT2DIR="${BT2ROOT}/${SAMPLE}"
SAMPLE_TMPDIR="${TMPROOT}/${SAMPLE}"
mkdir -p "$SAMPLE_TMPDIR" "$OUTDIR" "$BT2DIR"

# Skip if already fully built
if [[ -f "${OUTDIR}/.built_by_script" && -s "${OUTDIR}/combined.fa" && \
      -f "${BT2DIR}/combined.1.bt2" ]]; then
  echo "[i] Already built for $SAMPLE — skipping"
  exit 0
fi

# ── TEMP FILES ─────────────────────────────────────────────
TMP_FA="${SAMPLE_TMPDIR}/combined.fa.part"
TMP_MAP="${SAMPLE_TMPDIR}/contig_taxid.map.tsv.part"
TMP_MISSING="${SAMPLE_TMPDIR}/missing_taxids.txt"
> "$TMP_FA"
> "$TMP_MAP"
> "$TMP_MISSING"

# ── BUILD TARGET REFS ──────────────────────────────────────
n_ok=0
n_missing=0
OLD_IFS=$IFS
IFS=',' read -r -a TAXIDS <<< "$TAXID_CSV"
for taxid in "${TAXIDS[@]}"; do
  taxid=$(echo "$taxid" | tr -d '[:space:]')
  [[ -z "$taxid" ]] && continue

  taxdir="${REFDIR}/${taxid}"
  reffa="${taxdir}/ref.fa"
  if [[ ! -s "$reffa" ]]; then
    echo "$taxid" >> "$TMP_MISSING"
    n_missing=$(( n_missing + 1 ))
    continue
  fi

  "$AWK" -v T="$taxid" 'BEGIN{RS=">"; ORS=""}
    NR>1 {
      hdr = $0; sub(/\n.*/,"",hdr);
      seq = substr($0, index($0,"\n")+1);
      gsub(/\r/,"", seq);
      gsub(/\n/,"", seq);
      if (seq ~ /[ACGTNacgtn]/) {
        printf(">%s|%s\n", T, hdr);
        for (i=1; i<=length(seq); i+=80) print substr(seq,i,80) "\n";
        split(T "|" hdr, parts, " ");
        printf "%s\t%s\ttarget\n", parts[1], T >> "'"$TMP_MAP"'";
      } else {
        print "[WARN] skipping empty record: " hdr > "/dev/stderr";
      }
    }' "$reffa" >> "$TMP_FA"
  n_ok=$(( n_ok + 1 ))
done
IFS=$OLD_IFS

if [[ "$n_missing" -gt 0 ]]; then
  echo "[ERR] Missing refs for $SAMPLE:" >&2
  sort -u "$TMP_MISSING" >&2
  exit 3
fi

echo "[i] Taxids processed: $n_ok ok, $n_missing missing"

# ── ADD HOST/PHIX DECOY ────────────────────────────────────
# Strip any existing taxid| prefix before adding 9606|
# host_phix.fa from old pipeline may already contain 9606| headers
if [[ -s "$HOST_FA" ]]; then
  echo "[i] Adding host/phix decoy"
  "$AWK" 'BEGIN{RS=">"; ORS=""}
    NR>1 {
      hdr = $0; sub(/\n.*/,"",hdr);
      seq = substr($0, index($0,"\n")+1);
      gsub(/\r/,"", seq); gsub(/\n/,"", seq);
      if (seq ~ /[ACGTNacgtn]/) {
        clean_hdr = hdr; sub(/^[0-9]+\|/, "", clean_hdr);
        printf(">9606|%s\n", clean_hdr);
        for (i=1; i<=length(seq); i+=80) print substr(seq,i,80) "\n";
        split("9606|" clean_hdr, parts, " ");
        printf "%s\t9606\tdecoy\n", parts[1] >> "'"$TMP_MAP"'";
      } else {
        print "[WARN] skipping empty host record " hdr > "/dev/stderr";
      }
    }' "$HOST_FA" >> "$TMP_FA"
else
  echo "[WARN] host decoy not found: $HOST_FA — continuing without decoy"
fi

# ── CONTIG ROLE SUMMARY ────────────────────────────────────
sort "$TMP_MAP" | "$AWK" -F'\t' '{cnt[$3]++} END{for(k in cnt) print k"\t"cnt[k]}' \
  > "${SAMPLE_TMPDIR}/contig_role_counts.tsv" || true

# ── ATOMIC MOVE TO OUTPUT ──────────────────────────────────
mv -v "$TMP_FA"  "${OUTDIR}/combined.fa"
mv -v "$TMP_MAP" "${OUTDIR}/contig_taxid.map.tsv"
mv -v "${SAMPLE_TMPDIR}/contig_role_counts.tsv" "${OUTDIR}/contig_role_counts.tsv" || true

# ── SANITY CHECKS ──────────────────────────────────────────
COMBINED="${OUTDIR}/combined.fa"
echo "[i] $(date -Is) Combined FASTA size: $(stat -c '%s' "$COMBINED") bytes"

HEADCOUNT=$("$GREP" -c '^>' "$COMBINED" || echo 0)
if [[ "$HEADCOUNT" -lt 1 ]]; then
  echo "[ERR] combined.fa has no headers — aborting for $SAMPLE" >&2
  exit 1
fi
echo "[i] Contigs: $HEADCOUNT"

TOTALSEQ=$("$GREP" -c '^[ACGTNacgtn]' "$COMBINED" || echo 0)
if [[ "$TOTALSEQ" -lt 100 ]]; then
  echo "[ERR] combined.fa has <100 sequence lines — aborting ($SAMPLE)" >&2
  exit 1
fi
echo "[i] Sequence lines: $TOTALSEQ"

touch "${OUTDIR}/.built_by_script"
echo "[i] $(date -Is) combined.fa: $(ls -lh "${OUTDIR}/combined.fa")"
echo "[i] $(date -Is) contig map:  $(ls -lh "${OUTDIR}/contig_taxid.map.tsv")"
echo "[i] Contig role counts:"
cat "${OUTDIR}/contig_role_counts.tsv"

# ── BOWTIE2 INDEX ──────────────────────────────────────────
echo "[i] $(date -Is) Running bowtie2-build for $SAMPLE"
"$BOWTIE2BUILD" \
  --threads "$CPU" \
  "$COMBINED" \
  "${BT2DIR}/combined" \
  2>&1 | tee "${BT2DIR}/bt2_build.log"

if [[ -f "${BT2DIR}/combined.1.bt2" || -f "${BT2DIR}/combined.1.bt2l" ]]; then
  echo "[i] $(date -Is) Index built: ${BT2DIR}/combined"
else
  echo "[ERR] Index missing after build — check ${BT2DIR}/bt2_build.log" >&2
  exit 1
fi

# ── CLEANUP ────────────────────────────────────────────────
rm -rf "$SAMPLE_TMPDIR" || true
echo "[i] $(date -Is) Done. $OUTDIR and $BT2DIR"
exit 0

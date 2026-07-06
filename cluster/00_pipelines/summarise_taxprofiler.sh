#!/bin/bash
# summarise_taxprofiler.sh
# Summarise nf-core/taxprofiler outputs (host-removal + Kraken2 + Taxpasta) into CSVs.
# Usage:
#   bash summarise_taxprofiler.sh [OUTDIR]
# If OUTDIR is not given, defaults to:
#   /fast/AG_Forslund/shared/Theda/Ancient/results_ancient/taxprofiler_v1.2.4_1061678

set -euo pipefail

# --- Config ---
DEFAULT_RUN="/fast/AG_Forslund/shared/Theda/Ancient/results_ancient/taxprofiler_v1.2.4_1061678"
OUTDIR="${1:-$DEFAULT_RUN}"
SUMDIR="${OUTDIR}/summaries"

# --- Guards ---
if [[ -z "${OUTDIR:-}" || ! -d "$OUTDIR" ]]; then
  echo "[ERR] OUTDIR is unset or not a directory: '$OUTDIR'" >&2
  exit 1
fi

mkdir -p "$SUMDIR"
echo "[i] Summarising: $OUTDIR"
echo "[i] Writing CSVs to: $SUMDIR"

############################
# 1) Host-removal summary
############################
HOST_CSV="${SUMDIR}/host_removal_summary.csv"
echo "sample,mapped_reads,total_reads,pct_mapped" > "$HOST_CSV"

shopt -s nullglob
for f in "${OUTDIR}/samtools/stats/"*.stats; do
  b=$(basename "$f")
  sample="${b%%_*}"  # SRRxxxx_SRRxxxx.stats -> SRRxxxx

  # Be permissive to samtools stats wording: "sequences:" vs "number of sequences:"
  read -r mapped total unmapped < <(awk '
    $1=="SN" && $2=="reads"   && $3=="mapped:"        {m=$4}
    $1=="SN" && $2=="reads"   && $3=="unmapped:"      {u=$4}
    $1=="SN" && ($2=="sequences:" || ($2=="number" && $3=="of" && $4=="sequences:")) {
      t = ($2=="sequences:" ? $3 : $5)
    }
    END {print (m?m:0), (t?t:0), (u?u:0)}
  ' "$f")

  pct="0.00"
  if [[ "${total:-0}" -gt 0 ]]; then
    pct=$(awk -v m="$mapped" -v t="$total" 'BEGIN{printf "%.2f", (100.0*m/t)}')
  fi
  echo "${sample},${mapped},${total},${pct}" >> "$HOST_CSV"
done
shopt -u nullglob

# Sort by pct_mapped (desc)
{ head -n1 "$HOST_CSV"; tail -n +2 "$HOST_CSV" | sort -t, -k4,4gr; } > "${HOST_CSV}.tmp" && mv "${HOST_CSV}.tmp" "$HOST_CSV"

########################################
# Helper: get sample name from report
########################################
get_sample_from_report() {
  local rpt="$1" bn
  bn="$(basename "$rpt")"
  # New layout: SRRxxx_SRRxxx_kraken2_standard.kraken2.kraken2.report.txt
  if [[ "$bn" == *_kraken2*.report.txt ]]; then
    printf "%s" "${bn%%_*}"
  else
    # Older layout: .../kraken2/<SAMPLE>/kraken2_report.txt
    basename "$(dirname "$rpt")"
  fi
}

########################################
# Collect Kraken2 report paths (both layouts)
########################################
mapfile -t KRAKEN_REPORTS < <(
  find "${OUTDIR}/kraken2" -type f \
    \( -name "*kraken2*.report.txt" -o -name "kraken2_report.txt" \) \
  | sort
)

if [[ ${#KRAKEN_REPORTS[@]} -eq 0 ]]; then
  echo "[WARN] No Kraken2 reports found under ${OUTDIR}/kraken2"
fi

############################
# 2) Kraken2 inventory
############################
KRAKEN_INV="${SUMDIR}/kraken2_inventory.csv"
echo "sample,file,bytes" > "$KRAKEN_INV"
for path in "${KRAKEN_REPORTS[@]:-}"; do
  s="$(get_sample_from_report "$path")"
  size=$(wc -c < "$path" 2>/dev/null || echo 0)
  echo "${s},${path},${size}" >> "$KRAKEN_INV"
done

########################################
# 3) Top 10 species per sample
########################################
TOP10_CSV="${SUMDIR}/kraken2_top10_species.csv"
echo "sample,rank,pct,name" > "$TOP10_CSV"

for rpt in "${KRAKEN_REPORTS[@]:-}"; do
  s="$(get_sample_from_report "$rpt")"
  # Kraken2 report columns: pct | clade_reads | taxon_reads | rank | taxid | name
  # Use tab separator to keep the full "name" (with spaces) in $6
  awk -v s="$s" -F'\t' '$4=="S"{printf "%s,%d,%.2f,%s\n", s, ++i, $1, $6; if(i==10) exit}' "$rpt" >> "$TOP10_CSV" || true
done

########################################
# 4) Quick per-sample summary
#    reads_after_hostremoval = samtools "reads unmapped" (kept after host)
#    unclassified = Kraken2 line with name "unclassified" (taxon_reads)
#    classified   = reads_after_hostremoval - unclassified
########################################
QS_CSV="${SUMDIR}/quick_summary.csv"
echo "sample,reads_after_hostremoval,classified_reads,unclassified_reads,pct_classified" > "$QS_CSV"

# Build map: sample -> reads_after_hostremoval from samtools stats
declare -A AFTER_HOST
shopt -s nullglob
for f in "${OUTDIR}/samtools/stats/"*.stats; do
  b=$(basename "$f"); s="${b%%_*}"
  read -r total mapped unmapped < <(awk '
    $1=="SN" && $2=="reads"   && $3=="mapped:"        {m=$4}
    $1=="SN" && $2=="reads"   && $3=="unmapped:"      {u=$4}
    $1=="SN" && ($2=="sequences:" || ($2=="number" && $3=="of" && $4=="sequences:")) {
      t = ($2=="sequences:" ? $3 : $5)
    }
    END {print (t?t:0), (m?m:0), (u?u:0)}
  ' "$f")
  # Some samtools builds omit "reads unmapped" but we can derive it:
  if [[ "${unmapped:-0}" -eq 0 && "${total:-0}" -ge "${mapped:-0}" ]]; then
    unmapped=$(( total - mapped ))
  fi
  AFTER_HOST["$s"]="${unmapped:-0}"
done
shopt -u nullglob

# Walk Kraken reports to get unclassified and compute classified
for rpt in "${KRAKEN_REPORTS[@]:-}"; do
  s="$(get_sample_from_report "$rpt")"
  kept="${AFTER_HOST[$s]:-0}"
  # Kraken2 "unclassified" line has name exactly "unclassified"
  unclass=$(awk -F'\t' '$6=="unclassified"{print $3; exit}' "$rpt")
  unclass="${unclass:-0}"
  class=$(( kept - unclass )); if (( class < 0 )); then class=0; fi
  pctc=$(awk -v c="$class" -v k="$kept" 'BEGIN{printf "%.2f", (k>0?100.0*c/k:0)}')
  echo "${s},${kept},${class},${unclass},${pctc}" >> "$QS_CSV"
done

############################
# 5) Taxpasta tables (if any)
############################
TAXPASTA_CSV="${SUMDIR}/taxpasta_tables.csv"
echo "table_path,bytes" > "$TAXPASTA_CSV"

# Match common table names in any taxpasta/ dir, plus merged/abundance tables
find "$OUTDIR" -type f \
  \( -path "*/taxpasta/*.tsv" -o -path "*/taxpasta/*.csv" \
     -o -iregex '.*/\(merged\|abundance\).*\.\(tsv\|csv\)$' \
     -o -iname "*taxpasta*.tsv" -o -iname "*taxpasta*.csv" \) \
  -print0 \
| while IFS= read -r -d '' fp; do
    bytes=$(wc -c < "$fp" 2>/dev/null || echo 0)
    echo "${fp},${bytes}"
  done | sort >> "$TAXPASTA_CSV"

echo "[✓] Done. Files:"
ls -lh "$SUMDIR"

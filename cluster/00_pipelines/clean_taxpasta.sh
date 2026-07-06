#!/usr/bin/env bash
set -euo pipefail

# clean_taxpasta.sh — add names & lineage (K..S) to Taxpasta matrix without changing counts
# Usage:
#   clean_taxpasta.sh <RUN_OUTDIR> [TAXDUMP_DIR] [CONDA_ENV]
#
# Examples:
#   clean_taxpasta.sh /fast/.../taxprofiler_v1.2.4_1056102 \
#                     /fast/AG_Forslund/shared/Theda/.taxonkit
#   clean_taxpasta.sh /fast/.../taxprofiler_v1.2.4_1056102 \
#                     /fast/AG_Forslund/shared/Theda/.taxonkit kraktools
#
# Inputs (expected):
#   <RUN_OUTDIR>/taxpasta/kraken2_kraken2_standard.tsv
# Taxdump dir must contain: names.dmp, nodes.dmp (merged.dmp, delnodes.dmp optional)

RUN="${1:?Give taxprofiler run outdir}"
TAXDUMP_DIR="${2:-/fast/AG_Forslund/shared/Theda/.taxonkit}"
CONDA_ENV="${3:-}"

TP_IN="${RUN}/taxpasta/kraken2_kraken2_standard.tsv"
OUT_DIR="${RUN}/summaries"
mkdir -p "$OUT_DIR"

if [[ ! -f "$TP_IN" ]]; then
  echo "[ERR] Taxpasta matrix not found: $TP_IN" >&2
  exit 1
fi
for f in names.dmp nodes.dmp; do
  [[ -f "${TAXDUMP_DIR}/${f}" ]] || { echo "[ERR] ${f} not found in ${TAXDUMP_DIR}"; exit 1; }
done

# --- choose a TaxonKit command (PATH -> conda env -> explicit env) ---
TK_BASE="taxonkit"
if ! command -v taxonkit >/dev/null 2>&1; then
  if [[ -n "$CONDA_ENV" ]]; then
    TK_BASE="conda run --no-capture-output -n ${CONDA_ENV} taxonkit"
  elif command -v conda >/dev/null 2>&1 && conda info --envs | awk '{print $1}' | grep -qx "kraktools"; then
    TK_BASE="conda run --no-capture-output -n kraktools taxonkit"
  else
    echo "[ERR] 'taxonkit' not found in PATH and no usable conda env detected. Pass a CONDA_ENV as 3rd arg." >&2
    exit 1
  fi
fi
TK="${TK_BASE} --data-dir ${TAXDUMP_DIR}"

echo "[i] Taxpasta matrix: $TP_IN"
echo "[i] Using taxdump   : ${TAXDUMP_DIR}"
echo "[i] TaxonKit cmd    : ${TK_BASE} (with --data-dir set)"

# 0) collect unique taxids
cut -f1 "$TP_IN" | tail -n +2 | sort -u > "${OUT_DIR}/taxids.txt"

# 1) lineage ranks K..S via taxonkit — robust across versions
#    writes: taxid  kingdom  phylum  class  order  family  genus  species
TMP_FMT_ERR="${OUT_DIR}/._fmt_err.txt"
rm -f "$TMP_FMT_ERR"
if paste <(cat "${OUT_DIR}/taxids.txt") <(
  cat "${OUT_DIR}/taxids.txt" \
  | $TK lineage \
  | $TK reformat -F -r -f='{k}\t{p}\t{c}\t{o}\t{f}\t{g}\t{s}' 2>"$TMP_FMT_ERR" \
  | cut -f2-
) > "${OUT_DIR}/_taxid_ranks.tsv"; then
  echo "[i] Used taxonkit reformat (-f=...)"
else
  echo "[i] taxonkit reformat format flag not accepted; falling back to reformat2"
  paste <(cat "${OUT_DIR}/taxids.txt") <(
    cat "${OUT_DIR}/taxids.txt" \
    | $TK lineage \
    | $TK reformat2 -F -r -f k,p,c,o,f,g,s -s $'\t' \
    | cut -f2-
  ) > "${OUT_DIR}/_taxid_ranks.tsv"
fi
# cols: taxid  kingdom  phylum  class  order  family  genus  species

# 2) rank from nodes.dmp (authoritative)
awk -F'\|' 'BEGIN{OFS="\t"}{
  for(i=1;i<=NF;i++) gsub(/^[ \t]+|[ \t]+$/, "", $i)
  print $1,$3
}' "${TAXDUMP_DIR}/nodes.dmp" \
| sort -k1,1 > "${OUT_DIR}/_taxid2rank.tsv"
# cols: taxid  rank

# 3) scientific name from names.dmp (scientific name rows only)
awk -F'\|' 'BEGIN{OFS="\t"}{
  for(i=1;i<=NF;i++) gsub(/^[ \t]+|[ \t]+$/, "", $i)
} $4=="scientific name" {print $1,$2}' \
  "${TAXDUMP_DIR}/names.dmp" \
| sort -k1,1 > "${OUT_DIR}/_taxid2name.tsv"
# cols: taxid  name

# 4) join name + rank + K..S  -> taxid_lineage.tsv
#    final: taxid  name  rank  kingdom  phylum  class  order  family  genus  species
join -t $'\t' -1 1 -2 1 "${OUT_DIR}/_taxid2name.tsv" "${OUT_DIR}/_taxid2rank.tsv" \
  | join -t $'\t' -1 1 -2 1 - <(sort -k1,1 "${OUT_DIR}/_taxid_ranks.tsv") \
  > "${OUT_DIR}/taxid_lineage.tsv"
echo "[i] Wrote: ${OUT_DIR}/taxid_lineage.tsv"

# 5) add lineage to taxpasta (counts unchanged)
TP_WITH="${OUT_DIR}/taxpasta_with_lineage.tsv"
{
  read -r H
  printf "taxonomy_id\tname\trank\tkingdom\tphylum\tclass\torder\tfamily\tgenus\tspecies\t%s\n" "${H#*$'\t'}"
} < "$TP_IN" > "$TP_WITH"

awk -F'\t' 'NR==FNR{M[$1]=$0; next}
  FNR==1{next}
  {
    tid=$1
    if (tid in M) {
      printf "%s", M[tid]
      for(i=2;i<=NF;i++) printf "\t%s", $i
      printf "\n"
    } else {
      printf "%s\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA", tid
      for(i=2;i<=NF;i++) printf "\t%s", $i
      printf "\n"
    }
  }' "${OUT_DIR}/taxid_lineage.tsv" "$TP_IN" >> "$TP_WITH"
echo "[i] Wrote: $TP_WITH"

# 6) tidy long (optional, zeros dropped)
TP_LONG="${OUT_DIR}/taxpasta_long.csv"
echo "taxonomy_id,name,rank,kingdom,phylum,class,order,family,genus,species,sample,reads" > "$TP_LONG"
awk -F'\t' '
  NR==1{ for(i=11;i<=NF;i++) hdr[i]=$i; next }
  {
    tid=$1; name=$2; rk=$3; k=$4;p=$5;c=$6;o=$7;f=$8;g=$9;s=$10
    for(i=11;i<=NF;i++){
      if($i+0>0){
        printf "%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s,%s\n",
          tid,name,rk,k,p,c,o,f,g,s,hdr[i],$i
      }
    }
  }' "$TP_WITH" >> "$TP_LONG"
echo "[i] Wrote: $TP_LONG"
echo "[✓] Done."

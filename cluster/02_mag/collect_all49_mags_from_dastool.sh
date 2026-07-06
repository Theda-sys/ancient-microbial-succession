#!/bin/bash
# collect_all49_mags_from_dastool.sh

BASE="/fast/AG_Forslund/shared/Theda/Ancient/results_ancient/mag_tierB_megahit_ancient_chunks_pimped_20260127"
BIN_LIST="${BASE}/bin_names_all49.txt"
OUTDIR="${BASE}/gdtb_all49/genomes"

mkdir -p "$OUTDIR"

# Read bin names
mapfile -t bins < "$BIN_LIST"

echo "Collecting ${#bins[@]} MAG FASTA files from DASTool bins directories..."
echo ""

found=0
missing=0

for bin in "${bins[@]}"; do
  found_file=""
  
  # Search in each chunk's DASTool/bins directory
  for chunk in chunk_00 chunk_01 chunk_02 chunk_03; do
    candidate="${BASE}/${chunk}/GenomeBinning/DASTool/bins/${bin}.fa"
    
    if [ -f "$candidate" ]; then
      found_file="$candidate"
      break
    fi
  done
  
  if [ -n "$found_file" ]; then
    cp "$found_file" "${OUTDIR}/${bin}.fa"
    ((found++))
  else
    echo "MISSING: $bin"
    ((missing++))
  fi
done

echo ""
echo "=== Summary ==="
echo "Found:   $found MAGs"
echo "Missing: $missing MAGs"
echo "Output:  $OUTDIR"
echo ""

n_output=$(ls "$OUTDIR"/*.fa 2>/dev/null | wc -l)
echo "Files in output directory: $n_output"

if [ $n_output -ne 49 ]; then
  echo ""
  echo "WARNING: Expected 49 files, found $n_output"
fi

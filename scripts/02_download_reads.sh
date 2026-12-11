#!/bin/bash
# Step 2. Download the raw reads for the samples we compare.
#
# Reads come from NCBI's copy of SRA on Amazon's servers (free, public). Each
# run is one compact .sra file that holds the original reads and quality
# scores. This was about 50x faster than ENA from here (50 MB/s vs 1 MB/s).
# vdb-validate checks every file after download, so a broken transfer is
# caught here, not later. Step 3 unpacks the reads.
#
# Samples downloaded (from config/samples_rnaseq.tsv):
#   PDGFRa+ OPCs, wild type, P2 and P60       ->  6 samples
#   O4+ OPCs, P5 and P60, all treatments      -> 32 samples
#     (untreated, DMSO, KAT inhibitor, SUV420 inhibitor)
#
# Run from the project folder:  bash scripts/02_download_reads.sh
# About 150 GB, roughly 1 hour. Safe to re-run; verified files are skipped.

set -euo pipefail
source config/paths.sh

if [ ! -d "$(dirname "$DATA_DIR")" ]; then
  echo "External drive not found at $(dirname "$DATA_DIR"). Plug it in or edit config/paths.sh."
  exit 1
fi

# Pick the samples to download, one rule per line. Columns in the sample sheet:
# 1 sample, 5 runs, 10 cell_type, 11 age, 12 treatment, 13 genotype
mkdir -p data
awk -F "\t" '
  NR > 1 && $10 == "PDGFRa" && $13 == "WT" && ($11 == "P2" || $11 == "P60") { print $1, $5 }
  NR > 1 && $10 == "O4"                                                      { print $1, $5 }
' config/samples_rnaseq.tsv > data/download_list.txt

n=$(wc -l < data/download_list.txt | tr -d " ")
if [ "$n" -eq 0 ]; then
  echo "No samples selected. Check the column numbers above against config/samples_rnaseq.tsv."
  exit 1
fi
echo "Samples to download: $n"

mkdir -p "$TMP_DIR"

while read -r sample run; do
  file="$DATA_DIR/sra/$sample/$run.sra"
  temp="$TMP_DIR/$run.sra"

  if [ -f "$file.ok" ]; then
    continue    # downloaded and verified on an earlier run
  fi

  # Download to the laptop first (fast), check it, then move it to the drive.
  echo "$sample: downloading $run"
  curl -fsSL --retry 5 -C - -o "$temp" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"

  if vdb-validate "$temp" > /dev/null 2>&1; then
    mkdir -p "$(dirname "$file")"
    mv "$temp" "$file"
    touch "$file.ok"
    echo "$sample: verified and moved to drive"
  else
    echo "$sample: $run failed validation; deleting it. Re-run to try again."
    rm -f "$temp"
  fi
done < data/download_list.txt

# Count the verified runs from this list.
verified=0
while read -r sample run; do
  [ -f "$DATA_DIR/sra/$sample/$run.sra.ok" ] && verified=$((verified + 1))
done < data/download_list.txt
echo "Done. Verified runs: $verified of $n"

#!/bin/bash
# Step 2. Download the raw reads for the samples we compare.
#
# Samples (names from config/samples_rnaseq.tsv):
#   O4_...            O4+ OPCs, P5 and P60, all treatments   32 samples
#   PDGFRa_P2_...     PDGFRa+ OPCs, P2                        3 samples
#   PDGFRa_P60_...    PDGFRa+ OPCs, P60                       3 samples
#   OL_P18_...        Plp1-GFP+ oligodendrocytes, P18         3 samples
#   preOL_P60_...     Plp1-GFP+ pre-myelinating OLs, P60      3 samples
#
# Reads come from NCBI's free public copy of SRA on Amazon's servers. Each run
# is one .sra file holding the original reads and quality scores; step 3
# unpacks them. This was about 50 times faster than ENA from here.
#
# Each file is downloaded to the laptop first and moved to the external drive
# after it passes the check. The drive is slow with the many small writes a
# download makes (6 vs 50 MB/s), but fast at copying a whole file.
#
# Run from the project folder, with the external drive plugged in:
#   bash scripts/02_download_reads.sh
# About 150 GB, roughly 1 hour. If it stops, run it again: samples already
# on the drive are skipped.

# Stop at the first error, instead of carrying on with missing files.
set -e

source config/paths.sh
mkdir -p data "$TMP_DIR"

# Make the list of samples to download: the sample name (column 1) and its
# SRA run (column 5), for every sample whose name starts with O4_, PDGFRa_P2_,
# PDGFRa_P60_, OL_P18_ or preOL_P60_. Step 3 reads the same list.
grep -E "^O4_|^PDGFRa_P2_|^PDGFRa_P60_|^OL_P18_|^preOL_P60_" config/samples_rnaseq.tsv | cut -f 1,5 > data/download_list.txt
echo "Samples to download: $(wc -l < data/download_list.txt)"

while read -r sample run; do
  # A file on the drive has already passed the check, so skip it.
  if [ -f "$DATA_DIR/sra/$sample/$run.sra" ]; then
    echo "$sample: already downloaded"
    continue
  fi

  echo "$sample: downloading $run"
  curl -o "$TMP_DIR/$run.sra" "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"

  # Check the file is complete and not corrupted. If the check fails, the
  # script stops here; run it again to download that sample again.
  vdb-validate "$TMP_DIR/$run.sra"

  mkdir -p "$DATA_DIR/sra/$sample"
  mv "$TMP_DIR/$run.sra" "$DATA_DIR/sra/$sample/$run.sra"
done < data/download_list.txt

echo "Done."

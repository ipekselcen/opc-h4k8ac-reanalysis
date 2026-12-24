#!/bin/bash
# Step 12. Download the raw ChIP-seq reads.
#
# Samples (names from config/samples_chipseq.tsv), GSE240522, Dansu, Selcen et al. 2024:
#   PDGFRa_P5_H4K8ac_...   and  PDGFRa_P5_input_...    3 + 3 samples
#   PDGFRa_P60_H4K8ac_...  and  PDGFRa_P60_input_...   3 + 3 samples
# PDGFRa+ OPCs sorted from mouse brain; each H4K8ac sample has its own input.
#
# Same approach as step 2: each .sra file is downloaded to the laptop first,
# checked, then moved to the external drive (the drive is slow with the many
# small writes a download makes, but fast at copying a whole file).
#
# Run from the project folder, with the external drive plugged in and the
# conda environment active:
#   bash scripts/12_chipseq_download_reads.sh
# About 85 GB in all, 5-8 GB per sample. If it stops, run it again: samples
# already on the drive are skipped, and a half-finished download resumes.

# Stop at the first error, instead of carrying on with missing files.
set -e
source config/paths.sh

SRA_DIR="$DATA_DIR/chipseq/sra"
mkdir -p data "$TMP_DIR" "$SRA_DIR"

# Every sample marked "yes" in the include column: name (column 1) and SRA run (column 5).
awk -F'\t' 'NR > 1 && $2 == "yes" {print $1 "\t" $5}' config/samples_chipseq.tsv \
  > data/chipseq_download_list.txt
echo "Samples to download: $(wc -l < data/chipseq_download_list.txt)"

while read -r sample run; do
  # A file on the drive has already passed the check, so skip it.
  if [ -f "$SRA_DIR/$sample/$run.sra" ]; then
    echo "$sample: already downloaded"
    continue
  fi

  echo "$sample: downloading $run"
  # -C - resumes a half-finished download; --retry tries again after a dropped connection.
  curl -fsS --retry 5 -C - -o "$TMP_DIR/$run.sra" \
    "https://sra-pub-run-odp.s3.amazonaws.com/sra/$run/$run"

  # Check the file is complete and not corrupted. If the check fails, the
  # script stops here; run it again to download that sample again.
  vdb-validate "$TMP_DIR/$run.sra"

  mkdir -p "$SRA_DIR/$sample"
  mv "$TMP_DIR/$run.sra" "$SRA_DIR/$sample/$run.sra"
  echo "$sample: checked and moved to the drive"
done < data/chipseq_download_list.txt

echo "Done."

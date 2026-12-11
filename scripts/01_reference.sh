#!/bin/bash
# Step 1. Download the mouse transcriptome and build the salmon index.
#
# salmon matches reads to known transcript sequences, so it needs the GENCODE
# transcript file for GRCm39 (mm39). We also save a small table that links each
# transcript to its gene, used later in R to add transcripts up to genes.
#
# We build the index from transcripts only (no genome "decoys"): a decoy index
# for mouse needs more memory than the 16 GB on this laptop.
#
# Run from the project folder:  bash scripts/01_reference.sh
# Takes about 20 minutes. Safe to re-run; finished parts are skipped.

set -euo pipefail
source config/paths.sh

if [ ! -d "$DATA_DIR" ] && [ ! -d "$(dirname "$DATA_DIR")" ]; then
  echo "External drive not found at $(dirname "$DATA_DIR"). Plug it in or edit config/paths.sh."
  exit 1
fi

REF_DIR="$DATA_DIR/reference/gencode_$GENCODE_RELEASE"
URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_$GENCODE_RELEASE"
FASTA="gencode.v$GENCODE_RELEASE.transcripts.fa.gz"
mkdir -p "$REF_DIR"

# Download the transcript sequences and check they arrived intact.
if [ ! -f "$REF_DIR/$FASTA" ]; then
  echo "Downloading $FASTA"
  curl -fsSL --retry 3 -o "$REF_DIR/$FASTA" "$URL/$FASTA"
fi
expected=$(curl -fsSL --retry 5 --retry-all-errors "$URL/MD5SUMS" | grep " $FASTA$" | cut -d " " -f 1)
actual=$(md5 -q "$REF_DIR/$FASTA")
if [ "$expected" != "$actual" ]; then
  echo "Checksum mismatch for $FASTA. Delete it and run this script again."
  exit 1
fi
echo "$FASTA downloaded and verified."

# Build the salmon index. --gencode shortens the long GENCODE names to the
# transcript ID only (ENSMUST...), which is what tximport expects.
if [ ! -f "$REF_DIR/salmon_index/versionInfo.json" ]; then
  echo "Building salmon index (this is the slow part)"
  salmon index -t "$REF_DIR/$FASTA" -i "$REF_DIR/salmon_index" --gencode -p "$THREADS"
fi

# Transcript-to-gene table, taken from the FASTA headers. A header looks like:
# >ENSMUST00000193812.2|ENSMUSG00000102693.2|...|4933401J01Rik-201|4933401J01Rik|1070|TEC|
# The last field is the transcript type (e.g. retained_intron), not the gene type.
mkdir -p data/reference
echo -e "transcript_id\tgene_id\tgene_name\ttranscript_type" > data/reference/tx2gene.tsv
gunzip -c "$REF_DIR/$FASTA" | grep "^>" | sed "s/^>//" \
  | awk -F "|" -v OFS="\t" '{print $1, $2, $6, $8}' >> data/reference/tx2gene.tsv

echo "Done. Index: $REF_DIR/salmon_index"
echo "Transcripts in tx2gene table: $(($(wc -l < data/reference/tx2gene.tsv) - 1))"

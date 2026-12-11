#!/bin/bash
# Step 1. Download the mouse transcript sequences and build the salmon index.
#
# salmon matches reads to known transcript sequences, so it needs the GENCODE
# transcript file for the mouse genome GRCm39 (mm39), release M39. We also make
# a table that links each transcript to its gene, used later in R to add
# transcripts up to genes.
#
# The index is built from transcripts only. The bigger "decoy" index that also
# includes the genome needs more memory than this laptop has (16 GB).
#
# Run from the project folder, with the external drive plugged in:
#   bash scripts/01_reference.sh
# Takes about 20 minutes.

# Stop at the first error, instead of carrying on with missing files.
set -e

source config/paths.sh
REF_DIR="$DATA_DIR/reference/gencode_M39"
mkdir -p "$REF_DIR" data/reference

# 1. Download the transcript sequences (about 135 MB).
curl -o "$REF_DIR/gencode.vM39.transcripts.fa.gz" \
  https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39/gencode.vM39.transcripts.fa.gz

# 2. Build the salmon index. This is the slow part.
#    --gencode shortens each long GENCODE name to the transcript ID (ENSMUST...),
#    which is what tximport expects in R.
salmon index -t "$REF_DIR/gencode.vM39.transcripts.fa.gz" -i "$REF_DIR/salmon_index" \
  --gencode -p "$THREADS"

# 3. Make the transcript-to-gene table from the sequence names.
#    Each name looks like this, with fields separated by "|":
#    >ENSMUST00000193812.2|ENSMUSG00000102693.2|...|4933401J01Rik-201|4933401J01Rik|1070|TEC|
#    We keep field 1 (transcript ID), 2 (gene ID), 6 (gene name) and
#    8 (transcript type, for example protein_coding or retained_intron).
echo -e "transcript_id\tgene_id\tgene_name\ttranscript_type" > data/reference/tx2gene.tsv
gunzip -c "$REF_DIR/gencode.vM39.transcripts.fa.gz" | grep ">" | sed "s/>//" \
  | awk -F "|" -v OFS="\t" '{print $1, $2, $6, $8}' >> data/reference/tx2gene.tsv

echo "Done."

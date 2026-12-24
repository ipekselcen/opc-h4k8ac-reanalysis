#!/bin/bash
# Step 11. Download the mouse genome and build the bowtie2 index for ChIP-seq.
#
# ChIP-seq reads are aligned to the genome, not to transcripts as for RNA-seq,
# because H4K8ac can sit anywhere on chromatin: promoters, introns, enhancers.
# We use the GENCODE M39 genome (GRCm39/mm39), the same release as the RNA-seq,
# so gene coordinates match. The paper used GRCm38/mm10.
# "Primary assembly" means the chromosomes plus unplaced scaffolds.
#
# Run from the project folder, with the opc-chipseq environment active:
#   bash scripts/11_chipseq_reference.sh
# Downloads about 0.8 GB. Building the index takes 1-2 hours.

set -e
source config/paths.sh

REF_DIR="$DATA_DIR/reference/gencode_M39"
mkdir -p "$REF_DIR/bowtie2_index"

# 1. Download the genome sequence, check it, and unpack it.
#    -C - resumes a half-finished download; --retry tries again after a dropped connection.
URL=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39
curl -fsS --retry 5 -C - -o "$REF_DIR/GRCm39.primary_assembly.genome.fa.gz" \
  "$URL/GRCm39.primary_assembly.genome.fa.gz"
# Compare with GENCODE's checksum; stop if the file is damaged.
curl -fsS "$URL/MD5SUMS" | grep " GRCm39.primary_assembly.genome.fa.gz$" | cut -d " " -f 1 > "$REF_DIR/expected.md5"
md5 -q "$REF_DIR/GRCm39.primary_assembly.genome.fa.gz" | diff - "$REF_DIR/expected.md5"
gunzip -c "$REF_DIR/GRCm39.primary_assembly.genome.fa.gz" > "$REF_DIR/GRCm39.primary_assembly.genome.fa"

# 2. Build the bowtie2 index. This is the slow part.
bowtie2-build --threads "$THREADS" "$REF_DIR/GRCm39.primary_assembly.genome.fa" \
  "$REF_DIR/bowtie2_index/GRCm39"

# 3. Chromosome names and lengths, needed later for signal tracks.
samtools faidx "$REF_DIR/GRCm39.primary_assembly.genome.fa"
cut -f 1,2 "$REF_DIR/GRCm39.primary_assembly.genome.fa.fai" > "$REF_DIR/GRCm39.chrom.sizes"

echo "Done."

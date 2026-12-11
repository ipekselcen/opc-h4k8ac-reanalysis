#!/bin/bash
# Step 3. Trim adapters, check read quality, and count reads per transcript,
# one sample at a time.
#
# fasterq-dump  unpacks the .sra file into read 1 and read 2 FASTQ files on the
#               external drive (25-40 GB per sample, too big for the laptop).
# fastp         removes adapter sequence and discards low-quality reads (more
#               than 40% of bases below Q15). It also writes a quality report.
#               Trimming matters here: about half of the O4+ reads and a quarter
#               of the PDGFRa+ P60 reads run into adapter (short RNA fragments),
#               and salmon would discard reads with long adapter tails.
# salmon        assigns each read to the transcript it most likely came from.
# multiqc       gathers every fastp and salmon report into one page to review.
#
# The unpacked and trimmed reads are deleted once a sample is done; the .sra
# file stays on the drive as the raw data.
#
# Run from the project folder, after step 2:
#   bash scripts/03_trim_and_quantify.sh
# About 10-20 minutes per sample. If it stops, run it again: finished samples
# are skipped.

# Stop at the first error, instead of carrying on with missing files.
set -e

source config/paths.sh
INDEX="$DATA_DIR/reference/gencode_M39/salmon_index"
WORK="$DATA_DIR/work"    # temporary reads, deleted after each sample
mkdir -p "$WORK" data/salmon results/qc/fastp

# Go through the samples listed by step 2.
while read -r sample run; do
  if [ -f "data/salmon/$sample/quant.sf" ]; then
    echo "$sample: already done"
    continue
  fi
  if [ ! -f "$DATA_DIR/sra/$sample/$run.sra" ]; then
    echo "$sample: not downloaded yet, skipping"
    continue
  fi
  echo "$sample: starting"

  # 1. Unpack the reads into read 1 and read 2 files.
  #    --size-check off: skip the free-space check before unpacking (the
  #    external drive has plenty of room).
  fasterq-dump "$DATA_DIR/sra/$sample/$run.sra" --split-files --size-check off \
    --outdir "$WORK" --temp "$WORK" --threads "$THREADS"

  # 2. Trim adapters and remove low-quality reads.
  #    --detect_adapter_for_pe finds the adapter from where read 1 and read 2 overlap.
  fastp -i "$WORK/${run}_1.fastq" -I "$WORK/${run}_2.fastq" \
    -o "$WORK/${sample}_1.trimmed.fastq" -O "$WORK/${sample}_2.trimmed.fastq" \
    --detect_adapter_for_pe --thread "$THREADS" \
    --json "results/qc/fastp/$sample.json" --html "results/qc/fastp/$sample.html" \
    2> "results/qc/fastp/$sample.log"

  # 3. Count reads per transcript.
  #    -l A               detect the library type (strandedness) automatically
  #    --gcBias --seqBias correct known biases from library prep and sequencing;
  #                       this matters because the samples come from three studies
  #    --numGibbsSamples  repeat the estimate 30 times to record how certain each
  #                       transcript count is; needed later for isoforms, not genes
  salmon quant -i "$INDEX" -l A \
    -1 "$WORK/${sample}_1.trimmed.fastq" -2 "$WORK/${sample}_2.trimmed.fastq" \
    --gcBias --seqBias --numGibbsSamples 30 -p "$THREADS" \
    --radScratchDir "$WORK" \
    -o "data/salmon/$sample" 2> "data/salmon/$sample.log"

  # 4. Delete the unpacked and trimmed reads to free the space.
  rm "$WORK"/*.fastq

  # Show the share of reads salmon could place on a transcript.
  grep -i "mapping rate" "data/salmon/$sample/logs/salmon_quant.log"
done < data/download_list.txt

# 5. One quality report for all samples.
multiqc --force --outdir results/qc results/qc/fastp data/salmon
echo "Done. Open results/qc/multiqc_report.html to check read quality and mapping rates."

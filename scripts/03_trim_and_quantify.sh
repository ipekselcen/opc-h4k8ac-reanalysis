#!/bin/bash
# Step 3. Trim adapters, check read quality, and count reads per transcript,
# one sample at a time.
#
# fasterq-dump  unpacks the .sra file into read 1 and read 2 FASTQ files on the
#         external drive (25-40 GB per sample, too big for the laptop).
# fastp   removes adapter sequence, discards low-quality reads (more than 40%
#         of bases below Q15), and writes a quality report per sample. It does
#         not trim read ends by quality with these default settings.
#         Trimming is needed here: about half of the O4+ reads and a quarter of
#         the PDGFRa+ P60 reads run into adapter (short RNA fragments), and
#         salmon does not soft-clip read ends by default, so untrimmed reads
#         with long adapter tails would be discarded.
# salmon  assigns each read to the transcript it most likely came from.
#         --gcBias and --seqBias correct for known biases in library prep and
#         sequencing, which matters because the samples come from three studies.
#         --numGibbsSamples 30 repeats the estimate 30 times to record how
#         certain each transcript count is. Isoforms share most of their
#         sequence, so this is needed for isoform-level analysis later.
#         It is not used for gene-level DE.
# multiqc gathers every fastp and salmon report into one page to review.
#
# Unpacked and trimmed reads are deleted once a sample is done; the .sra file
# stays on the drive as the raw data.
#
# Run from the project folder:  bash scripts/03_trim_and_quantify.sh
# To process only some samples, give a list in the same format as
# data/download_list.txt (sample name and run, one per line):
#                                bash scripts/03_trim_and_quantify.sh my_list.txt
# About 10-20 minutes per sample. Safe to re-run; finished samples are skipped.

set -euo pipefail
source config/paths.sh

SAMPLE_LIST="${1:-data/download_list.txt}"

INDEX="$DATA_DIR/reference/gencode_$GENCODE_RELEASE/salmon_index"
WORK="$DATA_DIR/work"    # temporary reads and salmon's intermediate file
mkdir -p "$WORK" data/salmon results/qc/fastp

while read -r sample run; do
  if [ -f "data/salmon/$sample/quant.sf" ]; then
    continue    # already quantified
  fi
  if [ ! -f "$DATA_DIR/sra/$sample/$run.sra.ok" ]; then
    echo "== $sample: not downloaded yet, skipping (run step 2 first)"
    continue
  fi
  echo "== $sample"

  fasterq-dump --split-files --threads "$THREADS" --size-check off \
        --temp "$WORK" --outdir "$WORK" "$DATA_DIR/sra/$sample/$run.sra"

  fastp -i "$WORK/${run}_1.fastq" -I "$WORK/${run}_2.fastq" \
        -o "$WORK/${sample}_1.trimmed.fastq" -O "$WORK/${sample}_2.trimmed.fastq" \
        --detect_adapter_for_pe --thread "$THREADS" \
        --json "results/qc/fastp/$sample.json" --html "results/qc/fastp/$sample.html" \
        2> "results/qc/fastp/$sample.log"

  salmon quant -i "$INDEX" -l A \
        -1 "$WORK/${sample}_1.trimmed.fastq" -2 "$WORK/${sample}_2.trimmed.fastq" \
        --gcBias --seqBias --numGibbsSamples 30 -p "$THREADS" \
        --radScratchDir "$WORK" \
        -o "data/salmon/$sample" 2> "data/salmon/$sample.log"

  rm "$WORK/${run}_1.fastq" "$WORK/${run}_2.fastq" \
     "$WORK/${sample}_1.trimmed.fastq" "$WORK/${sample}_2.trimmed.fastq"
  echo "   mapping rate: $(grep -o '"percent_mapped": [0-9.]*' "data/salmon/$sample/aux_info/meta_info.json" | cut -d " " -f 2)%"
done < "$SAMPLE_LIST"

multiqc --force --outdir results/qc results/qc/fastp data/salmon
echo "Done. Open results/qc/multiqc_report.html to review read quality and mapping rates."

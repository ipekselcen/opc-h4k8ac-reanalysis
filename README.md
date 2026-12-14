# H4K8ac in adult oligodendrocyte progenitors: an end-to-end reanalysis

An independent reanalysis of the public data from Dansu\*, Selcen\* et al. (2024),
*J Cell Biol* 223(11):e202308064
([doi:10.1083/jcb.202308064](https://doi.org/10.1083/jcb.202308064)), starting
from raw reads and using the current mouse reference (GRCm39, GENCODE M39)
instead of mm10.

**Interactive results:** [ipekselcen.github.io/projects/4_project](https://ipekselcen.github.io/projects/4_project/)
(volcano plots and GSEA charts you can hover over).

## Key findings

- **The paper's O4+ result reproduces on the new genome.** 493 genes are higher
  and 540 lower in adult (P60) than neonatal (P5) O4+ OPCs, against 401 and 420
  in the paper (mm10).
- **Cell-cycle genes go in opposite directions depending on how the cells were
  prepared.** E2F targets is the strongest Hallmark gene set in both
  comparisons. It is higher at P60 in O4+ OPCs, which were expanded in culture
  before sequencing, and lower at P60 in PDGFRα+ OPCs sorted straight from the
  brain, as expected for slowly dividing adult OPCs. Culture can reverse an
  in vivo age difference.
- **The PDGFRα+ age comparison is confounded by batch.** The two ages come from
  two studies with different library kits and read lengths, so it is reported
  as supporting evidence only (see [Caution](#caution-pdgfrα-p2-vs-p60)).

![GSEA enrichment plots for Hallmark E2F targets in both comparisons](results/figures/gsea_e2f_targets_enrichment.png)

| Comparison | Higher in P60 | Lower in P60 | Paper (mm10) |
|---|---|---|---|
| O4+ P60 vs P5 | 493 | 540 | 401 / 420 |
| PDGFRα+ P60 vs P2 | 4,852 | 5,381 | see caution below |

GSEA (MSigDB Hallmark, padj < 0.05): in O4+ OPCs, cell-cycle sets (E2F targets,
G2M checkpoint, MYC targets) are higher in P60, and fatty acid metabolism and
oxidative phosphorylation are lower. In PDGFRα+ OPCs, cell-cycle sets are lower
in P60.

## Data

| Assay | GEO | Cells | Used here |
|---|---|---|---|
| RNA-seq | GSE263808 | O4+ OPCs, P5 and P60, sorted and expanded in culture; untreated, DMSO, KATi, SUV420i | untreated (3 x P5, 2 x P60) |
| RNA-seq | GSE66047 | PDGFRα+ OPCs, P2, and Plp1-GFP+ oligodendrocytes, P18, sorted directly from the brain | P2 OPCs; P18 OLs being added |
| RNA-seq | GSE122446 | PDGFRα+ OPCs and Plp1-GFP+ pre-myelinating OLs, P60, sorted directly from the brain | P60 OPCs; pre-OLs being added |
| ChIP-seq | GSE240522 | PDGFRα+ OPCs, H4K8ac and input, P5 and P60 | not yet |

Every sample, with its GEO and SRA IDs, is listed in `config/samples_rnaseq.tsv`
and `config/samples_chipseq.tsv`. I wrote these sample sheets by hand from the
SRA run tables in `config/metadata/`, which `scripts/fetch_metadata.py` downloads.

## Repository layout

```
config/          sample sheets, SRA metadata, data paths (paths.sh)
scripts/         numbered analysis steps, plus figure scripts for the website
workflow/envs/   conda environments with pinned tool versions
results/tables/  differential expression and GSEA results (CSV)
results/figures/ PCA, volcano and GSEA figures (PNG, PDF; JSON for the website)
renv.lock        R package versions
```

## Running the RNA-seq analysis

Large files go on an external drive; the folder is set in `config/paths.sh`.
Run every step from the project folder.

```bash
conda env create -f workflow/envs/rnaseq.yaml     # once
conda activate opc-rnaseq

bash scripts/01_reference.sh          # GENCODE M39 transcripts + salmon index   ~20 min
bash scripts/02_download_reads.sh     # 38 samples from SRA, checked             ~1 hour
bash scripts/03_trim_and_quantify.sh  # fastp + salmon, one sample at a time     10-20 min per sample

Rscript scripts/04_deseq2_pdgfra_p2_vs_p60.R   # PDGFRα+ P60 vs P2
Rscript scripts/05_deseq2_o4_p5_vs_p60.R       # O4+ P60 vs P5
Rscript scripts/07_gsea_age.R                  # GSEA for both age comparisons
Rscript scripts/08_gsea_enrichment_plots.R     # enrichment plots for E2F targets, both comparisons
Rscript scripts/volcano_for_website.R          # interactive volcano plots (JSON) for the website
Rscript scripts/gsea_for_website.R             # interactive GSEA bar charts (JSON) for the website
```

R packages are recorded in `renv.lock`; on a new computer, run `renv::restore()`
once in R. Tables go to `results/tables/`, figures to `results/figures/`, and the
read QC report to `results/qc/multiqc_report.html`.

## Choices worth knowing

- **salmon instead of subread/featureCounts.** The paper aligned to mm10 with
  subread. A STAR index for mm39 needs about 32 GB of memory and this laptop
  has 16 GB; salmon needs about 2 GB and is a standard, well-validated choice.
  The index is built from transcripts only (no genome decoys) for the same reason.
- **Adapters are trimmed.** Reads with adapter: about 50% in O4+, about 25% in
  PDGFRα+ P60, none in P2 (51 bp reads). salmon does not soft-clip read ends by
  default, so fastp removes adapters before quantification. With its default
  settings, fastp also discards low-quality reads (more than 40% of bases below
  Q15: 1-4% of reads here) but does not trim read ends by quality.
- **Ready for isoform analysis.** salmon counts reads per transcript and records
  the uncertainty of each estimate (30 Gibbs samples). Scripts 04 and 05 add
  transcripts up to genes; isoform-level analysis (differential transcript
  expression and usage) is planned for the O4+ data only, because the 51 bp P2
  reads are too short to separate isoforms reliably.
- **Cutoffs follow the paper.** PDGFRα+ P2 vs P60: FDR < 0.01 and |log2FC| > 1.
  O4+ P5 vs P60: FDR < 0.05 and |log2FC| > 1.
- **O4+ untreated samples only.** These are the samples behind the paper's age
  comparison. The DMSO samples in the same GEO series are the vehicle control
  for the KAT and SUV420 inhibitor experiments, so they are not used here.

## Caution: PDGFRα+ P2 vs P60

Both groups are untreated OPCs sorted from mouse brain, from two separate
studies by Sarah Moyon. They were made with different library kits (Ultra-Low
vs TruSeq), read lengths (51 vs 101 bp) and sequencers. Age and batch are the
same split, so no model can separate them.

The P60 samples also have very low Pdgfra and Cspg4 and high Plp1 compared with
P2 (`results/tables/pdgfra_P60_vs_P2_markers.csv`), and about half of all genes
come out as changed. Treat this comparison as supporting evidence, and confirm
key genes in the O4+ data, where both ages were processed together.

## Status

Done: RNA-seq gene level and GSEA, O4+ P60 vs P5 and PDGFRα+ P60 vs P2.

To do:
- OPC vs oligodendrocyte, each within one study and batch, to place P60 OPCs
  on the OPC-to-OL axis:
  - P2 PDGFRα+ OPCs vs P18 OLs, GSE66047.
  - P60 PDGFRα+ OPCs vs pre-myelinating OLs, GSE122446 (script 06 written).
- KAT and SUV420 inhibitors vs DMSO in O4+ OPCs, at P5 and P60.
- Isoform analysis (O4+ only).
- ChIP-seq (GSE240522).

## License

Code: MIT (see `LICENSE`). The data belong to their original GEO submitters.

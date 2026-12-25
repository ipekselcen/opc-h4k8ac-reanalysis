# H4K8ac in adult oligodendrocyte progenitors: an end-to-end reanalysis

An independent reanalysis of the public data from Dansu\*, Selcen\* et al. (2024),
*J Cell Biol* 223(11):e202308064
([doi:10.1083/jcb.202308064](https://doi.org/10.1083/jcb.202308064)), starting
from raw reads and using the current mouse reference (GRCm39, GENCODE M39)
instead of mm10.

**Interactive results:** [ipekselcen.github.io/projects/4_project](https://ipekselcen.github.io/projects/4_project/)
(volcano plots and GSEA charts you can hover over).

## Key findings

- **The paper's O4+ result reproduces on the new genome.** 357 genes are higher
  and 374 lower in adult (P60) than neonatal (P5) O4+ OPCs, against 401 and 420
  in the paper (mm10); without fold-change shrinkage, 493 and 540.
- **Cell-cycle genes go in opposite directions depending on how the cells were
  prepared.** E2F targets is the strongest Hallmark gene set in both
  comparisons. It is higher at P60 in O4+ OPCs, which were expanded in culture
  before sequencing, and lower at P60 in PDGFRα+ OPCs sorted straight from the
  brain, as expected for slowly dividing adult OPCs. Culture can reverse an
  in vivo age difference.
- **The PDGFRα+ age comparison is confounded by batch.** The two ages come from
  two studies with different library kits and read lengths, so it is reported
  as supporting evidence only (see [Caution](#caution-pdgfrα-p2-vs-p60)).
- **OPCs switch on cholesterol and myelin-lipid synthesis as they become
  oligodendrocytes** (P2 OPCs vs P18 OLs, one study). Cultured O4+ OPCs keep
  the myelin-lipid enzymes 10- to 60-fold lower than brain-sorted PDGFRα+ OPCs,
  and adult O4+ OPCs raise cholesterol synthesis and uptake genes while
  lowering export genes.

![GSEA enrichment plots for Hallmark E2F targets in both comparisons](results/figures/gsea_e2f_targets_enrichment.png)

| Comparison | Higher in P60 | Lower in P60 | Paper (mm10) |
|---|---|---|---|
| O4+ P60 vs P5 | 357 | 374 | 401 / 420 |
| PDGFRα+ P60 vs P2 | 4,748 | 5,290 | 2,747 / 4,366 |

Counts use shrunken fold changes (apeglm); without shrinkage they are 493 / 540
and 4,852 / 5,381 (`results/tables/*_summary.csv`).

GSEA (MSigDB Hallmark, padj < 0.05): in O4+ OPCs, cell-cycle sets (E2F targets,
G2M checkpoint, MYC targets) are higher in P60, and fatty acid metabolism and
oxidative phosphorylation are lower. In PDGFRα+ OPCs, cell-cycle sets are lower
in P60.

## Data

| Assay | GEO | Cells | Used here |
|---|---|---|---|
| RNA-seq | [GSE263808](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263808) [1] | O4+ OPCs, P5 and P60, sorted and expanded in culture; untreated, DMSO, KATi, SUV420i | untreated (3 x P5, 2 x P60); DMSO, KATi, SUV420i (script 16, waiting for quantification) |
| RNA-seq | [GSE66047](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66047) [2] | PDGFRα+ OPCs, P2, and Plp1-GFP+ oligodendrocytes, P18, sorted directly from the brain | P2 OPCs and P18 OLs |
| RNA-seq | [GSE122446](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE122446) [3] | PDGFRα+ OPCs and Plp1-GFP+ pre-myelinating OLs, P60, sorted directly from the brain | P60 OPCs and pre-OLs |
| ChIP-seq | [GSE240522](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240522) [1] | PDGFRα+ OPCs, H4K8ac and input, P5 and P60 | not yet |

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

bash scripts/run_rnaseq_analysis.sh   # every R step below, in order, one log per step
```

The R steps, which can also be run one at a time with `Rscript scripts/<step>.R`:

| Step | What it does |
|---|---|
| 04_deseq2_pdgfra_p2_vs_p60 | PDGFRα+ P60 vs P2 |
| 05_deseq2_o4_p5_vs_p60 | O4+ P60 vs P5 |
| 06_deseq2_opc_vs_ol | OPC vs oligodendrocyte, neonatal (P2 vs P18) and adult (P60) |
| 07_gsea_age | Hallmark and GO GSEA for both age comparisons |
| 08_gsea_enrichment_plots | E2F targets enrichment plots |
| 09_lineage_overview | marker heatmap and OPC-to-OL score for every sample |
| 13_lipid_programs | lipid pathway GSEA and within-sample pathway scores |
| 15_qc_summary | read counts, mapping rates, strandedness and sex genes per sample |
| 16_deseq2_inhibitors | KAT and SUV420 inhibitors vs DMSO, at P5 and P60 |
| volcano_for_website, gsea_for_website | interactive charts (JSON) for the website |

Steps 10 and 14 were removed; the ChIP-seq steps are 11 and 12 (see Status).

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
- **Fold changes are shrunken (apeglm).** Genes with few reads get noisy,
  inflated fold changes; shrinkage pulls those toward zero and leaves
  well-measured genes almost unchanged. The fold-change cutoff and all plots use
  the shrunken values; the unshrunken ones are kept in the
  `log2FoldChange_unshrunk` column. P values and the GSEA ranking statistic do
  not change. With only 2 vs 3 samples, the O4+ comparison is affected most
  (1,033 changed genes without shrinkage, 731 with).
- **O4+ untreated samples for the age comparison.** These are the samples
  behind the paper's age comparison. The DMSO samples in the same GEO series
  are the vehicle control for the KAT and SUV420 inhibitor experiments and are
  used only in step 16, with the paper's cutoffs for those experiments
  (FDR < 0.05, |log2FC| > 0.5).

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

Done:
- RNA-seq gene level and GSEA: O4+ P60 vs P5 and PDGFRα+ P60 vs P2.
- OPC vs oligodendrocyte, within each study (script 06), lineage overview
  (script 09) and lipid programs (script 13).
- QC summary for every sample (script 15, `results/tables/qc_summary.csv`).

In progress:
- KAT and SUV420 inhibitors vs DMSO in O4+ OPCs (script 16 written; 3 of 18
  inhibitor samples downloaded, none quantified yet).
- ChIP-seq (GSE240522): reference and bowtie2 index built (script 11);
  downloads started (script 12). Alignment, peaks and csaw windows next.

Planned:
- Isoform analysis (O4+ only).

## References

### Data

1. Dansu DK\*, Selcen I\*, Sauma S, Prentice E, Huang D, Li M, Moyon S, Casaccia P.
   Histone H4 acetylation differentially modulates proliferation in adult
   oligodendrocyte progenitors. *J Cell Biol* 223(11):e202308064 (2024).
   [doi:10.1083/jcb.202308064](https://doi.org/10.1083/jcb.202308064).
   \*Co-first authors.
2. Moyon S, Huynh JL, Dutta D, *et al.*, Casaccia P. Functional characterization
   of DNA methylation in the oligodendrocyte lineage. *Cell Rep* 15(4):748–760
   (2016). [doi:10.1016/j.celrep.2016.03.060](https://doi.org/10.1016/j.celrep.2016.03.060).
3. Moyon S, Frawley R, Marechal D, *et al.*, Casaccia P. TET1-mediated DNA
   hydroxymethylation regulates adult remyelination in mice. *Nat Commun*
   12:3359 (2021). [doi:10.1038/s41467-021-23735-3](https://doi.org/10.1038/s41467-021-23735-3).

If you use these data, please cite the original studies above.

### Methods and resources

| Step | Tool or resource | Version | Reference |
|---|---|---|---|
| Reference transcriptome | GENCODE mouse | M39 (GRCm39) | Mudge *et al.*, *Nucleic Acids Res* 2025, [doi:10.1093/nar/gkae1078](https://doi.org/10.1093/nar/gkae1078) |
| Download, unpack | SRA Toolkit | 3.4.1 | NCBI, [github.com/ncbi/sra-tools](https://github.com/ncbi/sra-tools) |
| Trimming, read QC | fastp | 1.4.0 | Chen *et al.*, *Bioinformatics* 2018, [doi:10.1093/bioinformatics/bty560](https://doi.org/10.1093/bioinformatics/bty560) |
| Quantification | salmon | 2.13.0 | Patro *et al.*, *Nat Methods* 2017, [doi:10.1038/nmeth.4197](https://doi.org/10.1038/nmeth.4197) |
| QC report | MultiQC | 1.35 | Ewels *et al.*, *Bioinformatics* 2016, [doi:10.1093/bioinformatics/btw354](https://doi.org/10.1093/bioinformatics/btw354) |
| Transcripts to genes | tximport | 1.40.0 | Soneson *et al.*, *F1000Res* 2015, [doi:10.12688/f1000research.7563.2](https://doi.org/10.12688/f1000research.7563.2) |
| Differential expression | DESeq2 | 1.52.0 | Love *et al.*, *Genome Biol* 2014, [doi:10.1186/s13059-014-0550-8](https://doi.org/10.1186/s13059-014-0550-8) |
| GSEA | fgsea | 1.38.0 | Korotkevich *et al.*, *bioRxiv* 2016, [doi:10.1101/060012](https://doi.org/10.1101/060012) |
| Gene sets | MSigDB Hallmark, via msigdbr | 26.2.0 | Liberzon *et al.*, *Cell Syst* 2015, [doi:10.1016/j.cels.2015.12.004](https://doi.org/10.1016/j.cels.2015.12.004); mouse collections: Castanza *et al.*, *Nat Methods* 2023, [doi:10.1038/s41592-023-02014-7](https://doi.org/10.1038/s41592-023-02014-7) |
| Gene sets | GO Biological Process | via msigdbr | Gene Ontology Consortium, *Genetics* 2023, [doi:10.1093/genetics/iyad031](https://doi.org/10.1093/genetics/iyad031) |

## Citing this repository

GitHub's "Cite this repository" button (from `CITATION.cff`) gives a ready
citation for this reanalysis.

## License

Code: MIT (see `LICENSE`). The data belong to their original GEO submitters.

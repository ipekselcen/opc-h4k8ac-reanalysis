# Download the SRA run table for each GEO dataset used in this project.
#
# Each table lists every sequencing run with its SRR ID, sample title,
# read count and sequencer. They are the raw record behind the two sample
# sheets, config/samples_rnaseq.tsv and config/samples_chipseq.tsv, which
# were written by hand from these tables.
#
# Run from the project folder, in the opc-metadata conda environment:
#   python scripts/fetch_metadata.py

import pandas as pd
from pysradb.sraweb import SRAweb

datasets = {
    "GSE263808": "O4+ OPCs, P5 and P60, untreated/DMSO/KATi/SUV420i (Dansu, Selcen et al. 2024)",
    "GSE66047":  "PDGFRa+ OPCs at P2 and OLs at P18 (Moyon et al. 2016)",
    "GSE122446": "PDGFRa+ OPCs and pre-myelinating OLs at P60 (Tet1 study)",
    "GSE240522": "H4K8ac ChIP-seq and inputs, PDGFRa+ OPCs, P5 and P60",
}

db = SRAweb()

for gse in datasets:
    # GEO and SRA use different IDs. One GEO series can point to several
    # SRA studies (GSE66047 has three), so we download each and stack them.
    studies = db.gse_to_srp(gse)["study_accession"].dropna().unique()
    tables = [db.sra_metadata(study, detailed=True) for study in studies]
    runs = pd.concat(tables)

    runs.to_csv(f"config/metadata/{gse}_runs.tsv", sep="\t", index=False)
    print(gse, len(runs), "runs:", datasets[gse])

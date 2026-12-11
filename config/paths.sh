# Paths and versions used by every script in scripts/.
# This is the only file to edit if the external drive or reference changes.

# Large files (raw reads, reference, salmon index) live on the external drive.
DATA_DIR="/Volumes/iselcen/opc-h4k8ac"

# Downloads land on the laptop first. The external drive (exFAT) is slow with
# the small writes a download makes (6 vs 50 MB/s) but fast for whole-file
# copies, so each verified file is then moved to the drive in one go.
# Needs about 5 GB free; empty once downloads finish.
TMP_DIR="$HOME/opc-h4k8ac-tmp"

# Mouse reference: genome GRCm39 (mm39), GENCODE annotation release M39.
GENCODE_RELEASE="M39"

# Number of CPU cores to use (this MacBook Air has 10).
THREADS=8

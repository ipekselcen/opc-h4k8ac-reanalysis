# Settings read by the shell scripts in scripts/.
# Edit this file if you run the analysis on another computer.

# Large files (raw reads, reference, salmon index) live on the external drive.
DATA_DIR="/Volumes/iselcen/opc-h4k8ac"

# Downloads go to the laptop first, then move to the drive (see step 2).
# Needs about 5 GB free; empty once downloads finish.
TMP_DIR="$HOME/opc-h4k8ac-tmp"

# Number of CPU cores to use (this MacBook Air has 10).
THREADS=8

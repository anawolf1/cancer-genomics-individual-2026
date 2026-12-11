#!/bin/bash
#SBATCH --job-name=cg_wally
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/wally_%j.out
#SBATCH --error=logs/wally_%j.err

# Step 06 (optional) - Read-level views of the two most informative SVs with wally:
#   1. chr1 RHD-RHCE inversion (only event called by both Delly and Manta)
#   2. chr8-chr12 translocation (chr12 breakpoint at the start of a FACETS amplicon)
# Each breakpoint is shown in tumor (AD2881) and normal (AD2882), +/- 500 bp.
# -p colours discordant read pairs by orientation; see `wally region --help` for
# further display options. The same regions can be opened in IGV instead.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"

OUT="$PROJECT/figures"
mkdir -p "$OUT"
cd "$OUT"

# BED: chrom, start, end, name (name becomes the PNG file name)
cat > wally_regions.bed <<EOF
chr1	25283143	25284143	chr1_inversion_bp1
chr1	25409278	25410278	chr1_inversion_bp2
chr8	49041032	49042032	t8_12_bp_chr8
chr12	16754320	16755320	t8_12_bp_chr12
EOF

singularity exec --bind /data "$WALLY_SIF" wally region \
    -p \
    -R wally_regions.bed \
    -g "$REF" \
    "$TUMOR_BAM" "$NORMAL_BAM"

ls -l *.png
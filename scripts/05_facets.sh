#!/bin/bash
#SBATCH --job-name=cg_facets
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=03:00:00
#SBATCH --output=logs/facets_%j.out
#SBATCH --error=logs/facets_%j.err

# Step 05 - Allele-specific copy number, tumor purity and ploidy with FACETS
# (facets-suite wrapper) from the pre-computed tumor/normal SNP pileup.
# FACETS jointly segments the depth log-ratio (logR) and B-allele signal (logOR)
# and fits purity/ploidy. --everything runs a sensitive (purity, cval 100) and a
# focal (hisens, cval 50) segmentation and writes plots, segments and gene-level calls.
# If run-facets-wrapper.R is not on PATH, use the path reported by 00_check_inputs.sh.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"

OUT="$RESULTS/facets"
mkdir -p "$OUT"
# The wrapper strips the leading "/" from --directory (writes to a relative
# data/users/... path), so run from inside the output folder with a relative path.
cd "$OUT"

singularity exec --bind /data "$FACETS_IMG" run-facets-wrapper.R \
    --counts-file "$FACETS_PILEUP" \
    --sample-id "${TUMOR_ID}__${NORMAL_ID}" \
    --directory . \
    --genome hg38 \
    --everything \
    --seed 100

echo "FACETS completed. Purity/ploidy are in $OUT/${TUMOR_ID}__${NORMAL_ID}/*.qc.txt / *_purity.out"
ls -R . | head -40

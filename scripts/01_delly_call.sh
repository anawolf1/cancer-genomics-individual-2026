#!/bin/bash
#SBATCH --job-name=cg_delly_call
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=6
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH --output=logs/delly_call_%j.out
#SBATCH --error=logs/delly_call_%j.err

# Step 01 - Delly SV discovery (`delly sr`, short-read mode) on tumor (AD2881)
# + matched normal (AD2882), using discordant read pairs and split reads.
# Tumor BAM first, then normal. Runtime (course slides): ~2.5-3 h, 48 GB, 6 cores.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"

OUT="$RESULTS/delly"
mkdir -p "$OUT"

export OMP_NUM_THREADS=2   # Delly parallelises over samples (max = number of BAMs)

singularity exec --bind /data "$DELLY_SIF" delly sr \
    -g "$REF" \
    -o "$OUT/delly_raw.bcf" \
    "$TUMOR_BAM" "$NORMAL_BAM"

echo "Delly call completed: $OUT/delly_raw.bcf"

#!/bin/bash
#SBATCH --job-name=cg_delly_filter
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/delly_filter_%j.out
#SBATCH --error=logs/delly_filter_%j.err

# Step 02 - Keep somatic SVs: present in the tumor, absent from the matched normal.
# The samples file maps the SM names from the BAM read groups to tumor/control
# (check the names with 00_check_inputs.sh and edit TUMOR_ID/NORMAL_ID if needed).

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load BCFtools/1.12-GCC-10.3.0

OUT="$RESULTS/delly"
test -s "$OUT/delly_raw.bcf"

printf "%s\ttumor\n%s\tcontrol\n" "$TUMOR_ID" "$NORMAL_ID" > "$OUT/samples.tsv"

singularity exec --bind /data "$DELLY_SIF" delly filter \
    -f somatic \
    -s "$OUT/samples.tsv" \
    -o "$OUT/delly_somatic.bcf" \
    "$OUT/delly_raw.bcf"

# PASS-only, as compressed VCF for downstream comparison and IGV
bcftools view -f PASS -O z -o "$OUT/delly_somatic.PASS.vcf.gz" "$OUT/delly_somatic.bcf"
bcftools index -t "$OUT/delly_somatic.PASS.vcf.gz"

echo "Raw calls:     $(bcftools view -H "$OUT/delly_raw.bcf" | wc -l)"
echo "Somatic:       $(bcftools view -H "$OUT/delly_somatic.bcf" | wc -l)"
echo "Somatic PASS:  $(bcftools view -H "$OUT/delly_somatic.PASS.vcf.gz" | wc -l)"

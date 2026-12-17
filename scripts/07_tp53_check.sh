#!/bin/bash
#SBATCH --job-name=cg_tp53_check
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=logs/tp53_check_%j.out
#SBATCH --error=logs/tp53_check_%j.err

# Step 07 - TP53 point mutations in the course SNV calls for AD2881 (Mutect2 PASS),
# their read support, and VEP annotation, to interpret the 17p copy-neutral LOH.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load BCFtools/1.12-GCC-10.3.0

VCF="$COURSE/VEP/input/Panagiotis_Chouvardas_2026/AD2881.PASS.vcf.gz"
OUT="$RESULTS/tp53"
mkdir -p "$OUT"

# PASS variants in TP53 (GRCh38 gene coordinates)
bcftools view -r chr17:7661779-7687546 "$VCF" > "$OUT/tp53_variants.vcf"
echo "== PASS variants in TP53"
grep -v '^#' "$OUT/tp53_variants.vcf" | cut -f1-7

# Read support per sample
echo; echo "== Read support (sample, ref/alt reads, allele fraction, depth)"
bcftools query -f '[%SAMPLE\t%AD\t%AF\t%DP\n]' "$OUT/tp53_variants.vcf"

# Annotation with the course VEP container (offline cache)
singularity exec --bind /data "$COURSE/VEP/vep.sif" vep \
    -i "$OUT/tp53_variants.vcf" -o "$OUT/tp53_vep.txt" --tab --force_overwrite \
    --offline --cache --dir_cache "$COURSE/VEP/vep_data" \
    --assembly GRCh38 --fasta "$REF" \
    --symbol --canonical --hgvs

echo; echo "== VEP, canonical transcript"
awk -F'\t' '/^#Uploaded/ || ($21=="YES")' "$OUT/tp53_vep.txt" | cut -f2,7,10,11,14,18,22,23

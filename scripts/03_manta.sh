#!/bin/bash
#SBATCH --job-name=cg_manta
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=12:00:00
#SBATCH --output=logs/manta_%j.out
#SBATCH --error=logs/manta_%j.err

# Step 03 - Manta somatic SV calling on tumor (AD2881) + matched normal (AD2882),
# from discordant pairs and split reads with local assembly.
# Restricted to chr1-22, X, Y (--callRegions): the many alt/decoy/HLA contigs
# made candidate generation exceed the time limit.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load BCFtools/1.12-GCC-10.3.0
module load HTSlib/1.12-GCC-10.3.0   # bgzip + tabix for the call-regions BED

OUT="$RESULTS/manta"
RUNDIR="$OUT/run"
mkdir -p "$OUT"
rm -rf "$RUNDIR"   # configManta.py refuses to reuse an existing run directory

# Call regions: primary chromosomes only (BED, bgzipped + tabix-indexed, as Manta requires)
grep -P '^chr([0-9]+|X|Y)\t' "$REF.fai" | awk 'BEGIN{OFS="\t"} {print $1, 0, $2}' \
    | bgzip -c > "$OUT/primary_chromosomes.bed.gz"
tabix -f -p bed "$OUT/primary_chromosomes.bed.gz"
echo "Call regions: $(zcat "$OUT/primary_chromosomes.bed.gz" | wc -l) chromosomes"

singularity exec --bind /data "$MANTA_SIF" configManta.py \
    --normalBam "$NORMAL_BAM" \
    --tumorBam "$TUMOR_BAM" \
    --referenceFasta "$REF" \
    --callRegions "$OUT/primary_chromosomes.bed.gz" \
    --runDir "$RUNDIR"

singularity exec --bind /data "$MANTA_SIF" python2 "$RUNDIR/runWorkflow.py" \
    -m local -j 8 -g 46

# Somatic, PASS-only calls
SOM="$RUNDIR/results/variants/somaticSV.vcf.gz"
test -s "$SOM"
bcftools view -f PASS -O z -o "$OUT/manta_somatic.PASS.vcf.gz" "$SOM"
bcftools index -t "$OUT/manta_somatic.PASS.vcf.gz"

echo "Somatic:       $(bcftools view -H "$SOM" | wc -l)"
echo "Somatic PASS:  $(bcftools view -H "$OUT/manta_somatic.PASS.vcf.gz" | wc -l)"
bcftools query -f '%INFO/SVTYPE\n' "$OUT/manta_somatic.PASS.vcf.gz" | sort | uniq -c
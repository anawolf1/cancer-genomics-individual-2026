#!/bin/bash
#SBATCH --job-name=cg_check_inputs
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=logs/check_inputs_%j.out
#SBATCH --error=logs/check_inputs_%j.err

# Step 00 - Sanity checks before the SV jobs:
#   * all inputs and containers exist
#   * sample names (SM) in the BAM read groups (Delly needs them for the samples file)
#   * BAM contigs match the reference FASTA (Delly/Manta fail or misbehave otherwise)
#   * the tool entry points can be found inside the containers

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load SAMtools/1.13-GCC-10.3.0

for f in "$TUMOR_BAM" "$NORMAL_BAM" "$REF" "$REF.fai" "$FACETS_PILEUP" \
         "$DELLY_SIF" "$MANTA_SIF" "$FACETS_IMG" "$WALLY_SIF"; do
    if [ -e "$f" ]; then echo "OK      $f"; else echo "MISSING $f"; fi
done

echo; echo "== Sample names (SM) in read groups"
for bam in "$TUMOR_BAM" "$NORMAL_BAM"; do
    echo "$(basename "$bam"): $(samtools view -H "$bam" | grep '^@RG' | grep -o 'SM:[^[:space:]]*' | sort -u | tr '\n' ' ')"
done

echo; echo "== Contig check (BAM header vs reference .fai)"
samtools view -H "$TUMOR_BAM" | awk '$1=="@SQ"{sub("SN:","",$2); sub("LN:","",$3); print $2"\t"$3}' | sort > /tmp/bam_contigs_$$.txt
cut -f1,2 "$REF.fai" | sort > /tmp/ref_contigs_$$.txt
echo "BAM contigs: $(wc -l < /tmp/bam_contigs_$$.txt), reference contigs: $(wc -l < /tmp/ref_contigs_$$.txt)"
echo "BAM contigs missing/different in reference: $(comm -23 /tmp/bam_contigs_$$.txt /tmp/ref_contigs_$$.txt | wc -l)"
comm -23 /tmp/bam_contigs_$$.txt /tmp/ref_contigs_$$.txt | head || true
rm -f /tmp/bam_contigs_$$.txt /tmp/ref_contigs_$$.txt
echo; echo "== Programs in BAM header (reference used for alignment)"
samtools view -H "$TUMOR_BAM" | grep '^@PG' | head -3 || true

echo; echo "== Tool entry points in containers"
singularity exec "$DELLY_SIF" bash -c 'command -v delly; delly 2>&1 | head -25' || echo "delly not on PATH"
singularity exec "$MANTA_SIF" bash -c 'command -v configManta.py || ls /usr/local/bin | grep -i manta' || echo "configManta.py not on PATH"
singularity exec "$FACETS_IMG" bash -c 'command -v run-facets-wrapper.R || find / -name "run-facets-wrapper.R" 2>/dev/null | head -1' || echo "facets wrapper not found"
singularity exec "$WALLY_SIF" bash -c 'command -v wally' || echo "wally not on PATH"

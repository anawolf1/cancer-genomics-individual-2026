#!/bin/bash
#SBATCH --job-name=cg_sv_summary
#SBATCH --partition=pibu_el8
#SBATCH --account=class-407009-ws-2026
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --output=logs/sv_summary_%j.out
#SBATCH --error=logs/sv_summary_%j.err

# Step 04 - Tabulate somatic PASS SVs from both callers into one flat table
# (caller, chrom, pos, end/mate, type, length) for comparison in Python.
# Delly writes translocations as SVTYPE=BND with CHR2/POS2; Manta writes BND
# records with the mate position in ALT - both are kept as-is for annotate_svs.py.

set -euo pipefail
source "${SLURM_SUBMIT_DIR:-.}/scripts/config.sh"
module load BCFtools/1.12-GCC-10.3.0

OUT="$RESULTS/summary"
mkdir -p "$OUT"

DELLY="$RESULTS/delly/delly_somatic.PASS.vcf.gz"
MANTA="$RESULTS/manta/manta_somatic.PASS.vcf.gz"
test -s "$DELLY" && test -s "$MANTA"

{
    printf "caller\tchrom\tpos\tid\talt\tsvtype\tend\tchr2\tpos2\tsvlen\n"
    bcftools query -f 'delly\t%CHROM\t%POS\t%ID\t%ALT\t%INFO/SVTYPE\t%INFO/END\t%INFO/CHR2\t%INFO/POS2\t%INFO/SVLEN\n' "$DELLY"
    bcftools query -f 'manta\t%CHROM\t%POS\t%ID\t%ALT\t%INFO/SVTYPE\t%INFO/END\t.\t.\t%INFO/SVLEN\n' "$MANTA"
} > "$OUT/sv_calls_both.tsv"

echo "== Somatic PASS SVs by caller and type"
tail -n +2 "$OUT/sv_calls_both.tsv" | cut -f1,6 | sort | uniq -c | tee "$OUT/sv_type_counts.txt"

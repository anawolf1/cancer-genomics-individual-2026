# Shared paths for all scripts. Sourced by every step; edit here only.

COURSE="/data/courses/cancergenomics/2026"
CONTAINERS="$COURSE/containers"

# Input BAMs: AD2881 = primary tongue tumor, AD2882 = adjacent normal tongue tissue (T2N0M0)
TUMOR_BAM="$COURSE/bam/AD2881.recal.bam"
NORMAL_BAM="$COURSE/bam/AD2882.recal.bam"
TUMOR_ID="AD2881"
NORMAL_ID="AD2882"

# Reference FASTA. Must match the contigs in the BAM headers. Run 00_check_inputs.sh first.
# Homo_sapiens_assembly38.fasta (Broad GRCh38 with alt/decoy/HLA, 3366 contigs) = reference used
# for the AD2881/AD2882 alignment (bwa mem @PG line); matches the BAM headers.
REF="${REF:-$COURSE/references/Homo_sapiens_assembly38.fasta}"

# FACETS input (pre-computed SNP pileup, tumor__normal)
FACETS_PILEUP="$COURSE/facets/AD2881__AD2882.snp_pileup.gz"

# Containers
DELLY_SIF="$CONTAINERS/delly.sif"
MANTA_SIF="$CONTAINERS/manta_1.6.0.sif"
FACETS_IMG="$CONTAINERS/facets-suite-dev.img"
WALLY_SIF="$CONTAINERS/wally.sif"

# Project output (not tracked by git)
PROJECT="${PROJECT:-/data/users/$USER/cancer-genomics-individual-2026}"
RESULTS="$PROJECT/results"

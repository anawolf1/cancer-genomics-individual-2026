# Cancer Genomics — Structural Analysis (individual project)

**University of Bern · Cancer Genomics, HS2026**
Ana Wolf Ruiz

## Goal

Run structural analysis on a tumor/normal whole-genome pair and identify potentially interesting
somatic changes (structural variants, copy-number alterations, purity, ploidy and clonality).

## Data

| Sample | Role | File |
| --- | --- | --- |
| AD2881 | Primary tongue squamous cell carcinoma (T2N0M0) | `/data/courses/cancergenomics/2026/bam/AD2881.recal.bam` |
| AD2882 | Adjacent normal tongue tissue (matched normal) | `/data/courses/cancergenomics/2026/bam/AD2882.recal.bam` |
| AD2881__AD2882 | Tumor/normal SNP pileup for FACETS | `/data/courses/cancergenomics/2026/facets/AD2881__AD2882.snp_pileup.gz` |

Whole-genome sequencing, 2 × 150 bp, aligned with `bwa mem` 0.7.17 to GRCh38 (ENA ERP147586).
Both samples are male (Delly read-depth sex check), which explains the single copy of chrX below.

**Reference genome.** The slides do not name a reference. The `@PG` line in the BAM header shows the
alignment used `Homo_sapiens_assembly38.fasta` (Broad GRCh38 with alt, decoy and HLA contigs,
3,366 sequences). The matching FASTA is `/data/courses/cancergenomics/2026/references/Homo_sapiens_assembly38.fasta`.
`scripts/00_check_inputs.sh` confirms that its contigs match the BAM headers exactly.

## Workflow

All paths are set in `scripts/config.sh`. Run the scripts from the repository root
(`mkdir -p logs` once, then `sbatch scripts/0X_*.sh`). Results are written to
`/data/users/$USER/cancer-genomics-individual-2026/results/` (not tracked by git).

| Script | Step | Tool | Why |
| --- | --- | --- | --- |
| `00_check_inputs.sh` | Inputs, sample names, BAM vs reference contigs | samtools 1.13 | Delly and Manta need the exact alignment reference and the read-group sample names |
| `01_delly_call.sh` | SV discovery, tumor + normal | Delly (`delly.sif`, `delly sr`) | Combines discordant read pairs and split reads; genotypes every call in both samples |
| `02_delly_filter.sh` | Somatic filter, PASS only | `delly filter -f somatic`, bcftools 1.12 | Keeps SVs supported in the tumor and absent from the matched normal |
| `03_manta.sh` | Somatic SV calling | Manta 1.6.0 | Second, assembly-based caller to cross-check Delly |
| `04_sv_summary.sh` | Combined table, counts per caller and type | bcftools 1.12 | Input for the comparison |
| `05_facets.sh` | Allele-specific copy number, purity, ploidy | FACETS 0.6.0 (facets-suite) | Purity and ploidy are needed to interpret copy number, allele fractions and clonality |
| `06_wally_plots.sh` | Read-level views of selected SVs (optional) | wally | Visual check of breakpoint support |
| `07_tp53_check.sh` | TP53 mutations in the course SNV calls, read support, VEP annotation | bcftools 1.12, VEP (`vep.sif`) | Interprets the 17p copy-neutral LOH (two-hit inactivation) |
| `analysis/annotate_svs.py` | Merge BND mates, read support, genes, copy number at breakpoints, Delly/Manta matching, artifact flags | Python 3 | Interpretation table `analysis/sv_events_annotated.tsv` |
| `analysis/plot_sv_cn.py` | Genome-wide copy-number + SV figure | Python 3, matplotlib | `figures/sv_cn_overview.png` |

Choices and settings:

- **Two SV callers.** Delly and Manta use the same read evidence (discordant pairs, split reads)
  but different algorithms: Delly clusters and genotypes, Manta assembles breakpoint graphs.
  Agreement between them is used as one measure of confidence.
- **Somatic, PASS only.** For both callers only somatic calls with `FILTER=PASS` are kept.
- **Delly** was run with default settings (`delly sr`, the short-read mode of this Delly version).
  Runtime: about 3 h 20 min with 6 cores and 48 GB RAM.
- **Manta** with default settings, restricted to the primary chromosomes (chr1–22, X, Y) with
  `--callRegions`. The first run on the full reference hit the 4 h time limit: candidate generation
  stalled on the alt, decoy and HLA contigs. The restricted run finished in about 50 minutes.
- **FACETS** through the facets-suite wrapper with `--everything --genome hg38 --seed 100`. The
  purity run (cval 100) is reported. The first attempt ran out of memory at 16 GB; 64 GB was enough.
- **Annotation.** Genes within 10 kb of a breakpoint are taken from the hg38 gene coordinates in the
  FACETS gene-level output, which also gives the copy number at each breakpoint. A Delly and a Manta
  event count as the same SV if both breakpoints lie within 1 kb.

To regenerate the table and figure from the cluster results (Python 3 with matplotlib):

```bash
python3 analysis/annotate_svs.py \
    --delly results/delly/delly_somatic.PASS.vcf.gz \
    --manta results/manta/manta_somatic.PASS.vcf.gz \
    --facets-genes results/facets/AD2881__AD2882/AD2881__AD2882.gene_level.txt \
    --out analysis/sv_events_annotated.tsv
python3 analysis/plot_sv_cn.py \
    --facets-genes results/facets/AD2881__AD2882/AD2881__AD2882.gene_level.txt \
    --svs analysis/sv_events_annotated.tsv \
    --out figures/sv_cn_overview.png
```

## Results

![Genome-wide copy number and somatic SVs](figures/sv_cn_overview.png)

*A: FACETS total and minor-allele copy number. B: somatic PASS SVs from Delly and Manta. Arcs join
the two breakpoints of translocations and of events longer than 5 Mb. The FACETS diagnostic plot is in
`figures/facets_AD2881__AD2882.png`.*

### Purity, ploidy and copy number (FACETS)

| Metric | Value |
| --- | --- |
| Purity | 0.30 |
| Ploidy | 2.1 |
| Whole-genome doubling | No |
| Fraction of genome altered | 0.15 |
| Segments | 277, of which 55 (8.6%) subclonal |
| Homozygous deletions | 3 |

Main alterations:

| Region | Copy number (total/minor) | Cell fraction | Genes of note |
| --- | --- | --- | --- |
| 3q (136.9–176.9 Mb and 187.2–195.2 Mb) | 3/1, gain | 0.20 | TP63 |
| 5p (0.8–47.1 Mb) | 3/1, gain | 0.20 | TERT |
| 8q (47.1–84.6 Mb) | 4–5/2, tetrasomy with focal amplifications | 0.13–0.19 | — |
| 9q34 (127.4–138.2 Mb) | 3/1, gain | 0.13 | NOTCH1, TSC1, ABL1 |
| 12p (16.7–37.4 Mb) | 5/1 focal amplification, then 3/1 gain | 0.20–0.25 | — |
| 17p (0.15–21.3 Mb) | 2/0, copy-neutral LOH | 0.15 | TP53, MAP2K4, NCOR1, FLCN |
| chrX | 1/0 | — | expected: male patient |

### Structural variants

| | Delly | Manta |
| --- | --- | --- |
| Raw calls | 89,605 | — |
| Somatic | 10 | 60 |
| Somatic PASS | 8 | 15 records (9 events) |
| Types (PASS) | 4 DEL, 2 INV, 2 BND | 4 translocations, 2 intrachromosomal BND pairs, 1 DEL, 2 tandem DUP |
| Shared with the other caller | 1 | 1 |

Annotated list of all somatic PASS events (genes, read support, copy number, caller match,
artifact flags): `analysis/sv_events_annotated.tsv`.

### Read-level views (wally)

`scripts/06_wally_plots.sh` draws the reads around each breakpoint (±500 bp) in the tumor (top
panel) and the normal (bottom panel). Grey pairs are normal; coloured pairs are discordant (wrong
orientation or insert size).

| chr1 inversion, breakpoint 1 (25,283,643) | chr1 inversion, breakpoint 2 (25,409,778) |
| --- | --- |
| <img src="figures/chr1_inversion_bp1.png" width="380"> | <img src="figures/chr1_inversion_bp2.png" width="380"> |

Further views of the chr8–chr12 translocation: `figures/t8_12_bp_chr8.png`, `figures/t8_12_bp_chr12.png`.
Interpretation of all results is in the written report.


## Failed steps, warnings and how they were handled

| Step | Problem | Fix |
| --- | --- | --- |
| Delly, Manta | Reference mismatch (BAM 3,366 contigs vs 195) | Used `Homo_sapiens_assembly38.fasta`, identified from the BAM `@PG` line |
| Manta | Time limit (4 h) during candidate generation | Restricted to chr1–22, X, Y with `--callRegions`; 12 h limit |
| FACETS | Out of memory at 16 GB; output written to a relative path | 64 GB; run from inside the output folder |
| Delly | Warning: BAM index older than BAM | Index files are part of the course data; likely harmless, not changed |

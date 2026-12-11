#!/usr/bin/env python3
"""Genome-wide overview figure for AD2881 vs AD2882.

Panel A: FACETS allele-specific copy number (total and minor) per segment.
Panel B: somatic PASS SVs per caller (Delly, Manta). Intrachromosomal events are
         drawn as arcs, translocations as curved links between the two breakpoints.
         Breakpoints on unplaced/alt contigs cannot be placed and are left out.

Usage:
  python3 analysis/plot_sv_cn.py \
      --facets-genes results/facets/AD2881__AD2882/AD2881__AD2882.gene_level.txt \
      --svs analysis/sv_events_annotated.tsv \
      --out figures/sv_cn_overview.png
"""

import argparse
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import PathPatch
from matplotlib.path import Path

CHROMS = [f"chr{i}" for i in range(1, 23)] + ["chrX"]
# hg38 primary chromosome lengths
LENGTHS = [248956422, 242193529, 198295559, 190214555, 181538259, 170805979, 159345973,
           145138636, 138394717, 133797422, 135086622, 133275309, 114364328, 107043718,
           101991189, 90338345, 83257441, 80373285, 58617616, 64444167, 46709983,
           50818468, 156040895]

# Default validated categorical palette, slots 1-2 (validate_palette.js: PASS;
# orange < 3:1 contrast -> identity is also carried by marker shape + legend)
CALLER_COLOR = {"delly": "#257de0", "manta": "#f47230"}
CALLER_MARKER = {"delly": "o", "manta": "^"}
TEXT, TEXT2, GRID = "#191919", "#666666", "#e6e6e6"

OFFSET, cum = {}, 0
for c, L in zip(CHROMS, LENGTHS):
    OFFSET[c] = cum
    cum += L
GENOME = cum


def gpos(chrom, pos):
    return OFFSET[chrom] + int(pos) if chrom in OFFSET else None


def load_segments(path):
    segs = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            chrom = "chrX" if r["chrom"] == "23" else f"chr{r['chrom']}"
            key = (chrom, int(r["seg_start"]), int(r["seg_end"]))
            if key not in segs and r["tcn.em"] != "NA":
                segs[key] = (int(r["tcn.em"]), None if r["lcn.em"] == "NA" else int(r["lcn.em"]))
    return segs


def arc(ax, x1, x2, y0, height, color, lw=1.6):
    xm = (x1 + x2) / 2
    path = Path([(x1, y0), (xm, y0 + height), (x2, y0)], [Path.MOVETO, Path.CURVE3, Path.CURVE3])
    ax.add_patch(PathPatch(path, fill=False, edgecolor=color, lw=lw, alpha=0.9))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--facets-genes", required=True)
    ap.add_argument("--svs", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "axes.edgecolor": TEXT2, "axes.labelcolor": TEXT,
                         "xtick.color": TEXT2, "ytick.color": TEXT2})
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(13, 6.2), sharex=True,
                                   gridspec_kw={"height_ratios": [1.1, 1], "hspace": 0.12})

    # chromosome shading
    for i, c in enumerate(CHROMS):
        if i % 2 == 0:
            for ax in (ax1, ax2):
                ax.axvspan(OFFSET[c], OFFSET[c] + LENGTHS[i], color="#f5f5f5", lw=0, zorder=0)

    # Panel A: copy number
    for (c, s, e), (tcn, lcn) in load_segments(args.facets_genes).items():
        x1, x2 = gpos(c, s), gpos(c, e)
        if x1 is None:
            continue
        ax1.hlines(min(tcn, 6) + 0.06, x1, x2, color=TEXT, lw=2.4, zorder=3)
        if lcn is not None:
            ax1.hlines(min(lcn, 6) - 0.06, x1, x2, color="#9c9c9c", lw=2.4, zorder=2)
    ax1.set_ylim(-0.4, 6.4)
    ax1.set_yticks(range(0, 7))
    ax1.set_ylabel("Copy number")
    ax1.grid(axis="y", color=GRID, lw=0.6, zorder=1)
    ax1.legend(handles=[Line2D([], [], color=TEXT, lw=2.4, label="Total copy number"),
                        Line2D([], [], color="#9c9c9c", lw=2.4, label="Minor allele copy number")],
               loc="upper left", frameon=False, ncol=2)
    ax1.set_title("A  FACETS copy number (purity 0.30, ploidy 2.1)", loc="left", color=TEXT, fontsize=10)
    for label, chrom, pos, y in [("17p CN-LOH\n(TP53)", "chr17", 8e6, 3.45),
                                 ("5p gain\n(TERT)", "chr5", 2.3e7, 3.45),
                                 ("3q gain\n(TP63)", "chr3", 1.6e8, 3.45),
                                 ("8q / 12p subclonal\namplification", "chr10", 6e7, 5.35)]:
        ax1.annotate(label, (gpos(chrom, pos), y), ha="center", va="bottom", fontsize=8, color=TEXT2)

    # Panel B: SVs
    rows = {"delly": 1.0, "manta": 0.0}
    for r in csv.DictReader(open(args.svs), delimiter="\t"):
        x1, x2 = gpos(r["chrom1"], r["pos1"]), gpos(r["chrom2"], r["pos2"])
        y0, col = rows[r["caller"]], CALLER_COLOR[r["caller"]]
        placed = [x for x in (x1, x2) if x is not None]
        # arcs only where they are visible at genome scale (translocations, events > 5 Mb)
        if len(placed) == 2 and (r["chrom1"] != r["chrom2"] or abs(x2 - x1) > 5e6):
            width = abs(x2 - x1)
            height = 0.12 + 0.55 * min(1.0, width / 4e8) if r["chrom1"] != r["chrom2"] else 0.18
            arc(ax2, x1, x2, y0, height, col)
        ax2.scatter(placed, [y0] * len(placed), s=42, color=col, marker=CALLER_MARKER[r["caller"]],
                    edgecolor="white", linewidth=1.5, zorder=4)
    ax2.annotate("chr1 inversion (RHD–RHCE)\ncalled by both", (gpos("chr1", 25.3e6), 1.0),
                 xytext=(gpos("chr2", 1.2e8), 1.6), fontsize=8, color=TEXT,
                 arrowprops={"arrowstyle": "-", "color": TEXT2, "lw": 0.8})
    ax2.annotate("chr8–chr12 translocation\nat amplicon boundary", (gpos("chr12", 16.75e6), 0.0),
                 xytext=(gpos("chr13", 5e7), 0.75), fontsize=8, color=TEXT,
                 arrowprops={"arrowstyle": "-", "color": TEXT2, "lw": 0.8})
    ax2.set_ylim(-0.35, 1.95)
    ax2.set_yticks([0, 1])
    ax2.set_yticklabels(["Manta\n(9 events)", "Delly\n(8 events)"])
    ax2.legend(handles=[Line2D([], [], marker="o", color="w", markerfacecolor=CALLER_COLOR["delly"], markersize=8, label="Delly breakpoint"),
                        Line2D([], [], marker="^", color="w", markerfacecolor=CALLER_COLOR["manta"], markersize=8, label="Manta breakpoint")],
               loc="upper right", frameon=False, ncol=2)
    ax2.set_title("B  Somatic PASS structural variants (arcs join the two breakpoints of an event)",
                  loc="left", color=TEXT, fontsize=10)

    ax2.set_xlim(0, GENOME)
    ax2.set_xticks([OFFSET[c] + L / 2 for c, L in zip(CHROMS, LENGTHS)])
    ax2.set_xticklabels([c.replace("chr", "") for c in CHROMS], fontsize=8)
    ax1.tick_params(axis="x", length=0)
    ax2.tick_params(axis="x", length=0)
    for ax in (ax1, ax2):
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.text(0.01, 0.005, "AD2881 (tongue SCC) vs matched normal AD2882 · GRCh38 · "
             "the Delly BND with one end on chr4_GL000008v2_random is drawn at its chr21 end only",
             fontsize=7.5, color=TEXT2)
    fig.savefig(args.out, dpi=200, bbox_inches="tight", facecolor="white")
    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()

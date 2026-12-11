#!/usr/bin/env python3
"""Annotate somatic PASS SVs from Delly and Manta (AD2881 vs AD2882).

For every SV event this script:
  * merges Manta BND mate records into one event,
  * extracts read support in tumor and normal (Delly: DV/RV alt vs DR/RR ref;
    Manta: PR/SR alt vs ref) and an approximate tumor allele fraction,
  * finds genes overlapping each breakpoint (+/- FLANK bp) using the gene
    coordinates in the FACETS gene-level table (hg38),
  * adds the FACETS total/minor copy number and cancer cell fraction at each breakpoint,
  * matches Delly and Manta events whose breakpoints lie within MATCH_DIST bp,
  * flags calls in regions prone to mapping artifacts (unplaced/alt contigs,
    acrocentric short arms, chr9 pericentromeric segmental duplications).

Usage:
  python3 analysis/annotate_svs.py \
      --delly results/delly/delly_somatic.PASS.vcf.gz \
      --manta results/manta/manta_somatic.PASS.vcf.gz \
      --facets-genes results/facets/AD2881__AD2882/AD2881__AD2882.gene_level.txt \
      [--cancer-genes cancerGeneList.txt] \
      --out analysis/sv_events_annotated.tsv
"""

import argparse
import csv
import gzip
import re
from collections import defaultdict

FLANK = 10_000        # bp around a breakpoint that counts as "hitting" a gene
MATCH_DIST = 1_000    # bp: max breakpoint distance for a Delly/Manta match
TUMOR, NORMAL = "AD2881", "AD2882"

# Regions where short-read SV calls are frequently mapping artifacts (hg38, approximate)
ARTIFACT_REGIONS = [
    ("chr9", 38_000_000, 70_000_000, "chr9 pericentromeric segmental duplications"),
    ("chr21", 0, 13_000_000, "chr21 acrocentric p-arm / centromere"),
    ("chr22", 0, 15_500_000, "chr22 acrocentric p-arm / centromere"),
    ("chr13", 0, 18_000_000, "chr13 acrocentric p-arm / centromere"),
    ("chr14", 0, 18_000_000, "chr14 acrocentric p-arm / centromere"),
    ("chr15", 0, 19_000_000, "chr15 acrocentric p-arm / centromere"),
]


def open_vcf(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_info(field):
    info = {}
    for item in field.split(";"):
        key, _, val = item.partition("=")
        info[key] = val if val else True
    return info


def read_vcf(path):
    samples, records = [], []
    with open_vcf(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            cols = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = cols[9:]
                continue
            fmt = cols[8].split(":")
            gts = {s: dict(zip(fmt, v.split(":"))) for s, v in zip(samples, cols[9:])}
            records.append({"chrom": cols[0], "pos": int(cols[1]), "id": cols[2],
                            "alt": cols[4], "info": parse_info(cols[7]), "gt": gts})
    return records


def bnd_mate(alt):
    m = re.search(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]", alt)
    return (m.group(1), int(m.group(2))) if m else (None, None)


def delly_events(path):
    events = []
    for r in read_vcf(path):
        i, t, n = r["info"], r["gt"][TUMOR], r["gt"][NORMAL]
        svtype = i["SVTYPE"]
        if svtype == "BND":
            chrom2, pos2 = i["CHR2"], int(i["POS2"])
        else:
            chrom2, pos2 = r["chrom"], int(i["END"])
        precise = "PRECISE" in i
        # precise calls are genotyped on split reads (RR/RV), imprecise on pairs (DR/DV)
        t_ref, t_alt = (int(t["RR"]), int(t["RV"])) if precise else (int(t["DR"]), int(t["DV"]))
        n_ref, n_alt = (int(n["RR"]), int(n["RV"])) if precise else (int(n["DR"]), int(n["DV"]))
        events.append({
            "caller": "delly", "id": r["id"], "svtype": svtype,
            "chrom1": r["chrom"], "pos1": r["pos"], "chrom2": chrom2, "pos2": pos2,
            "size": abs(int(i["SVLEN"])) if svtype != "BND" else "",
            "precise": precise,
            "support": f"PE={i.get('PE', 0)};SR={i.get('SR', 0)}",
            "tumor_alt": t_alt, "tumor_ref": t_ref, "normal_alt": n_alt,
            "tumor_gt": t["GT"],
        })
    return events


def manta_alt_ref(gt):
    alt = ref = 0
    for key in ("PR", "SR"):
        if key in gt:
            r_, a_ = (int(x) for x in gt[key].split(","))
            ref, alt = ref + r_, alt + a_
    return ref, alt


def manta_events(path):
    events, seen = [], set()
    for r in read_vcf(path):
        i = r["info"]
        if r["id"] in seen:
            continue
        svtype = i["SVTYPE"]
        if svtype == "BND":
            seen.add(i["MATEID"])
            chrom2, pos2 = bnd_mate(r["alt"])
            # an intrachromosomal BND pair is an inversion/complex junction, not a translocation
            if chrom2 == r["chrom"]:
                svtype = "BND(intra)"
        else:
            chrom2, pos2 = r["chrom"], int(i["END"])
        t_ref, t_alt = manta_alt_ref(r["gt"][TUMOR])
        n_ref, n_alt = manta_alt_ref(r["gt"][NORMAL])
        size = abs(int(i["SVLEN"])) if "SVLEN" in i else (abs(pos2 - r["pos"]) if chrom2 == r["chrom"] else "")
        events.append({
            "caller": "manta", "id": r["id"], "svtype": svtype,
            "chrom1": r["chrom"], "pos1": r["pos"], "chrom2": chrom2, "pos2": pos2,
            "size": size, "precise": "IMPRECISE" not in i,
            "support": f"SOMATICSCORE={i.get('SOMATICSCORE', '')}",
            "tumor_alt": t_alt, "tumor_ref": t_ref, "normal_alt": n_alt,
            "tumor_gt": "",
        })
    return events


def load_facets_genes(path):
    """Gene coordinates (hg38) + FACETS copy number per gene, indexed by chromosome."""
    genes = defaultdict(list)
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            chrom = row["chrom"]
            chrom = "chrX" if chrom == "23" else f"chr{chrom}"
            genes[chrom].append({
                "gene": row["gene"], "start": int(row["gene_start"]), "end": int(row["gene_end"]),
                "tsg": row["tsg"] == "TRUE", "tcn": row["tcn.em"], "lcn": row["lcn.em"],
                "cf": row["cf.em"], "seg_start": int(row["seg_start"]), "seg_end": int(row["seg_end"]),
                "cn_state": row["cn_state"],
            })
    return genes


def genes_at(genes, chrom, pos):
    return [g for g in genes.get(chrom, [])
            if g["start"] - FLANK <= pos <= g["end"] + FLANK]


def nearest_gene(genes, chrom, pos):
    best = None
    for g in genes.get(chrom, []):
        d = 0 if g["start"] <= pos <= g["end"] else min(abs(pos - g["start"]), abs(pos - g["end"]))
        if best is None or d < best[1]:
            best = (g["gene"], d)
    return f"{best[0]} ({best[1] / 1000:.0f} kb)" if best else "NA"


def cn_at(genes, chrom, pos):
    for g in genes.get(chrom, []):
        if g["seg_start"] <= pos <= g["seg_end"]:
            return f"{g['tcn']}/{g['lcn']} (cf {g['cf']}, {g['cn_state']})"
    return "NA"


def artifact_flag(chrom, pos):
    if "_" in chrom or chrom in ("chrM", "chrEBV"):
        return "unplaced/alt contig"
    for c, s, e, label in ARTIFACT_REGIONS:
        if chrom == c and s <= pos <= e:
            return label
    return ""


def same_event(a, b):
    def close(c1, p1, c2, p2):
        return c1 == c2 and abs(p1 - p2) <= MATCH_DIST
    direct = close(a["chrom1"], a["pos1"], b["chrom1"], b["pos1"]) and close(a["chrom2"], a["pos2"], b["chrom2"], b["pos2"])
    swapped = close(a["chrom1"], a["pos1"], b["chrom2"], b["pos2"]) and close(a["chrom2"], a["pos2"], b["chrom1"], b["pos1"])
    return direct or swapped


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--delly", required=True)
    ap.add_argument("--manta", required=True)
    ap.add_argument("--facets-genes", required=True)
    ap.add_argument("--cancer-genes", help="optional OncoKB cancerGeneList.txt (first column = gene symbol)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    cancer = set()
    if args.cancer_genes:
        with open(args.cancer_genes) as fh:
            next(fh)
            cancer = {line.split("\t")[0].strip() for line in fh if line.strip()}

    genes = load_facets_genes(args.facets_genes)
    dl, mt = delly_events(args.delly), manta_events(args.manta)

    for d in dl:
        d["matched"] = ",".join(m["id"] for m in mt if same_event(d, m))
    for m in mt:
        m["matched"] = ",".join(d["id"] for d in dl if same_event(d, m))

    cols = ["caller", "id", "svtype", "chrom1", "pos1", "chrom2", "pos2", "size", "precise",
            "support", "tumor_alt", "tumor_ref", "tumor_af", "normal_alt", "tumor_gt",
            "genes_bp1", "genes_bp2", "nearest_gene_bp1", "nearest_gene_bp2", "tsg_hit", "cancer_gene_hit", "cn_bp1", "cn_bp2",
            "artifact_flag", "matched_other_caller"]
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for e in dl + mt:
            g1, g2 = genes_at(genes, e["chrom1"], e["pos1"]), genes_at(genes, e["chrom2"], e["pos2"])
            names = {g["gene"] for g in g1 + g2}
            depth = e["tumor_alt"] + e["tumor_ref"]
            flags = {artifact_flag(e["chrom1"], e["pos1"]), artifact_flag(e["chrom2"], e["pos2"])} - {""}
            w.writerow([
                e["caller"], e["id"], e["svtype"], e["chrom1"], e["pos1"], e["chrom2"], e["pos2"],
                e["size"], e["precise"], e["support"], e["tumor_alt"], e["tumor_ref"],
                f"{e['tumor_alt'] / depth:.2f}" if depth else "NA", e["normal_alt"], e["tumor_gt"],
                ",".join(g["gene"] for g in g1) or "-", ",".join(g["gene"] for g in g2) or "-",
                nearest_gene(genes, e["chrom1"], e["pos1"]), nearest_gene(genes, e["chrom2"], e["pos2"]),
                ",".join(sorted(g["gene"] for g in g1 + g2 if g["tsg"])) or "-",
                ",".join(sorted(names & cancer)) or "-",
                cn_at(genes, e["chrom1"], e["pos1"]), cn_at(genes, e["chrom2"], e["pos2"]),
                ";".join(sorted(flags)) or "-", e["matched"] or "-",
            ])
    print(f"Delly events: {len(dl)}, Manta events: {len(mt)} -> {args.out}")


if __name__ == "__main__":
    main()

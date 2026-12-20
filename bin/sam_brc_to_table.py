#!/usr/bin/env python3
"""Convert bam-readcount .brc files into historical per-sample .counts tables."""

import argparse
import csv
from pathlib import Path


BASES = ["A", "C", "T", "G", "N"]


def read_sites(path):
    sites = []
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row in reader:
            if not row:
                continue
            sites.append((row[0], int(row[1])))
    return sites


def parse_brc(path):
    data = {}
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4:
                continue
            chrom = fields[0]
            pos = int(fields[1])
            cov = int(fields[3])
            row = {"cov": cov, **{base: 0 for base in BASES}}
            for field in fields[5:]:
                sub = field.split(":")
                if sub and sub[0] in row:
                    row[sub[0]] = int(sub[1])
            data[(chrom, pos)] = row
    return data


def bulk_site_order(sites, data):
    # The original bulk converter added uncovered positions after observed ones
    # within each chromosome. Tumor and normal tables can therefore differ in order.
    targets = set(sites)
    by_chrom = {}
    for chrom, pos in data:
        if (chrom, pos) in targets:
            by_chrom.setdefault(chrom, []).append(pos)
    for chrom, pos in sites:
        if (chrom, pos) not in data:
            by_chrom.setdefault(chrom, []).append(pos)
    for chrom, positions in by_chrom.items():
        for pos in positions:
            yield chrom, pos


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("site_list")
    parser.add_argument("brc_dir")
    parser.add_argument("out_dir")
    parser.add_argument("--bulk-order", action="store_true")
    args = parser.parse_args()

    sites = read_sites(args.site_list)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    brc_files = sorted(Path(args.brc_dir).glob("*.brc"))
    if not brc_files:
        raise SystemExit(f"ERROR: no .brc files found in {args.brc_dir}")

    for brc_file in brc_files:
        data = parse_brc(brc_file)
        sample = brc_file.stem
        out_path = out_dir / f"{sample}.counts"
        with open(out_path, "w", newline="") as out:
            writer = csv.writer(out, delimiter="\t", lineterminator="\n")
            writer.writerow(["CHROM", "POS", "cov", *BASES])
            ordered = bulk_site_order(sites, data) if args.bulk_order else sites
            for chrom, pos in ordered:
                row = data.get((chrom, pos), {"cov": 0, **{base: 0 for base in BASES}})
                writer.writerow([chrom, pos, row["cov"], *[row[base] for base in BASES]])
        print(out_path)


if __name__ == "__main__":
    main()

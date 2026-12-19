#!/usr/bin/env python3
"""Build a historical-style var_presence.tsv from bam-readcount counts.

Output coding matches p21-brc_var_presence.py:
  1  coverage >= threshold and ALT depth >= threshold
  0  coverage >= threshold and ALT depth < threshold
 -1  coverage < threshold
"""

import argparse
import csv
from pathlib import Path


BASES = {"A", "C", "G", "T", "N"}


def read_variants(path):
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"CHROM", "POS", "REF", "ALT"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"ERROR: variants file missing columns: {sorted(missing)}")
        return list(reader)


def read_counts(path):
    data = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"CHROM", "POS", "cov", *BASES}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"ERROR: counts file {path} missing columns: {sorted(missing)}")
        for row in reader:
            key = (row["CHROM"], row["POS"])
            data[key] = row
    return data


def call_presence(row, alt, cov_threshold, alt_threshold):
    cov = int(row.get("cov", 0))
    alt_depth = int(row.get(alt, 0)) if alt in BASES else 0
    if cov < cov_threshold:
        return -1
    if alt_depth >= alt_threshold:
        return 1
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir")
    parser.add_argument("variants")
    parser.add_argument("counts", nargs="+")
    parser.add_argument("-c", "--coverage", type=int, default=1)
    parser.add_argument("-a", "--alt-depth", type=int, default=1)
    args = parser.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    variants = read_variants(args.variants)
    samples = []
    sample_calls = {}
    for counts_path in args.counts:
        path = Path(counts_path)
        sample = path.stem
        samples.append(sample)
        counts = read_counts(path)
        calls = []
        for variant in variants:
            key = (variant["CHROM"], variant["POS"])
            row = counts.get(key, {"cov": "0"})
            calls.append(call_presence(row, variant["ALT"], args.coverage, args.alt_depth))
        sample_calls[sample] = calls

    out_path = out_dir / "var_presence.tsv"
    with open(out_path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow([*samples, "CHROM", "POS", "REF", "ALT"])
        for idx, variant in enumerate(variants):
            writer.writerow(
                [*[sample_calls[sample][idx] for sample in samples],
                 variant["CHROM"], variant["POS"], variant["REF"], variant["ALT"]]
            )
    print(out_path)


if __name__ == "__main__":
    main()

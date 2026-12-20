#!/usr/bin/env python3
"""Build Sequoia NR/NV matrices from per-cell nucleotide count tables.

The historical Sequoia workflow used two matrices:
  NR: total read depth at each variant site
  NV: read depth supporting the ALT allele at each variant site

Input count tables are expected to have:
  CHROM POS cov A C T G N
and the variant list is expected to have:
  CHROM POS REF ALT
"""

import argparse
import csv
import re
from pathlib import Path


BASES = {"A", "C", "G", "T", "N"}


def sample_name_from_counts(path, donor_id=None):
    name = Path(path).name
    if name.endswith(".counts"):
        name = name[: -len(".counts")]
    if donor_id:
        match = re.search(rf"{re.escape(str(donor_id))}_sc_(\d+)", name)
        if match:
            return "sc_" + match.group(1)
    match = re.search(r"_sc_(\d+)", name)
    if match:
        return "sc_" + match.group(1)
    return name


def read_variants(path):
    variants = []
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"CHROM", "POS", "REF", "ALT"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"ERROR: {path} missing columns: {sorted(missing)}")
        for row in reader:
            alt = row["ALT"].upper()
            if alt not in BASES:
                raise SystemExit(f"ERROR: unsupported ALT base {alt!r} in {path}")
            variants.append(
                {
                    "CHROM": row["CHROM"],
                    "POS": row["POS"],
                    "REF": row["REF"].upper(),
                    "ALT": alt,
                }
            )
    return variants


def read_counts(path):
    counts = {}
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = {"CHROM", "POS", "cov", "A", "C", "G", "T", "N"}
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"ERROR: {path} missing columns: {sorted(missing)}")
        for row in reader:
            counts[(row["CHROM"], row["POS"])] = {
                "cov": int(row["cov"]),
                "A": int(row["A"]),
                "C": int(row["C"]),
                "G": int(row["G"]),
                "T": int(row["T"]),
                "N": int(row["N"]),
            }
    return counts


def site_id(variant):
    chrom = variant["CHROM"]
    if chrom.startswith("chr"):
        chrom = chrom[3:]
    return "_".join([chrom, variant["POS"], variant["REF"], variant["ALT"]])


def write_raw_depth(path, samples, rows, value_key):
    with open(path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(samples + ["CHROM", "POS", "REF", "ALT"])
        for row in rows:
            variant = row["variant"]
            writer.writerow(
                [row["values"][sample][value_key] for sample in samples]
                + [variant["CHROM"], variant["POS"], variant["REF"], variant["ALT"]]
            )


def write_sequoia_matrix(path, samples, rows, value_key):
    with open(path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(samples)
        for row in rows:
            writer.writerow(
                [site_id(row["variant"])]
                + [row["values"][sample][value_key] for sample in samples]
            )


def build_rows(variants, count_paths, donor_id=None, historical=False):
    samples = [sample_name_from_counts(path, donor_id) if historical else Path(path).stem for path in count_paths]
    if len(samples) != len(set(samples)):
        raise SystemExit(f"ERROR: duplicate sample names parsed from counts: {samples}")

    count_maps = {
        sample: read_counts(path) for sample, path in zip(samples, count_paths)
    }
    rows = []
    for variant in variants:
        values = {}
        key = (variant["CHROM"], variant["POS"])
        for sample in samples:
            count = count_maps[sample].get(key)
            if count is None:
                count = {"cov": 0, "A": 0, "C": 0, "G": 0, "T": 0, "N": 0}
            values[sample] = {
                "total": count["cov"],
                "variant": count[variant["ALT"]],
            }
        rows.append({"variant": variant, "values": values})
    return samples, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--variants", required=True)
    parser.add_argument("--counts-dir", required=True)
    parser.add_argument("--raw-totaldepth", required=True)
    parser.add_argument("--raw-variantdepth", required=True)
    parser.add_argument("--sequoia-totaldepth", required=True)
    parser.add_argument("--sequoia-variantdepth", required=True)
    parser.add_argument("--donor-id")
    parser.add_argument('--historical-cell-names', action='store_true')
    args = parser.parse_args()

    variants = read_variants(args.variants)
    count_paths = sorted(Path(args.counts_dir).glob("*.counts"))
    if not count_paths:
        raise SystemExit(f"ERROR: no .counts files found in {args.counts_dir}")

    samples, rows = build_rows(variants, count_paths, args.donor_id, args.historical_cell_names)
    Path(args.raw_totaldepth).parent.mkdir(parents=True, exist_ok=True)
    Path(args.raw_variantdepth).parent.mkdir(parents=True, exist_ok=True)
    Path(args.sequoia_totaldepth).parent.mkdir(parents=True, exist_ok=True)
    Path(args.sequoia_variantdepth).parent.mkdir(parents=True, exist_ok=True)

    write_raw_depth(args.raw_totaldepth, samples, rows, "total")
    write_raw_depth(args.raw_variantdepth, samples, rows, "variant")
    write_sequoia_matrix(args.sequoia_totaldepth, samples, rows, "total")
    write_sequoia_matrix(args.sequoia_variantdepth, samples, rows, "variant")

    print(f"samples={len(samples)}")
    print(f"variants={len(rows)}")
    print(f"raw_totaldepth={args.raw_totaldepth}")
    print(f"raw_variantdepth={args.raw_variantdepth}")
    print(f"sequoia_totaldepth={args.sequoia_totaldepth}")
    print(f"sequoia_variantdepth={args.sequoia_variantdepth}")


if __name__ == "__main__":
    main()

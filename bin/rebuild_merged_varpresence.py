#!/usr/bin/env python3
"""Rebuild a historical-style merged.tsv from wide var_presence matrices."""

import argparse
import csv
import hashlib
import os
import re
from collections import Counter


META = ["CHROM", "POS", "REF", "ALT"]


def normalize_sample(name):
    match = re.search(r"(?:^|[-_])(sc_\d+|hsc_\d+|mpp_\d+)(?:\.|$)", name)
    if match:
        return match.group(1)
    return name


def read_matrix(path, exact_names=False):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit(f"ERROR: no header in {path}")
        missing = [field for field in META if field not in reader.fieldnames]
        if missing:
            raise SystemExit(f"ERROR: missing {','.join(missing)} in {path}")
        sample_cols = [field for field in reader.fieldnames if field not in META]
        names = sample_cols if exact_names else [normalize_sample(col) for col in sample_cols]
        if not names or len(set(names)) != len(names) or not all(names):
            raise SystemExit(f"ERROR: missing or colliding historical cell IDs in {path}: {names}")
        rows = []
        for row in reader:
            out = {name: row[col] for name, col in zip(names, sample_cols)}
            for field in META:
                out[field] = row[field]
            rows.append(out)
        return rows, names


def present_calls(rows, sample_cols):
    calls = set()
    sites = set()
    values = Counter()
    for row in rows:
        site = tuple(row[field] for field in META)
        sites.add(site)
        for sample in sample_cols:
            value = row.get(sample, "")
            values[value] += 1
            if value == "1":
                calls.add(site + (sample,))
    return calls, sites, values


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bulk", required=True)
    parser.add_argument("--hc", required=True)
    parser.add_argument("--conbase", required=True)
    parser.add_argument("--scan2", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--reference-merged")
    parser.add_argument("--exact-names", action="store_true")
    args = parser.parse_args()

    inputs = [
        ("bulk", args.bulk),
        ("hc", args.hc),
        ("conbase", args.conbase),
        ("scan2", args.scan2),
    ]
    for label, path in inputs:
        if not os.path.exists(path):
            raise SystemExit(f"ERROR: missing {label}: {path}")

    caller_rows = []
    sample_order = None
    input_summaries = []
    for label, path in inputs:
        rows, sample_cols = read_matrix(path, args.exact_names)
        if sample_order is None:
            sample_order = sample_cols
        elif set(sample_cols) != set(sample_order):
            raise SystemExit(
                f"ERROR: sample columns differ for {label}; got {sample_cols}, expected {sample_order}"
            )
        calls, sites, values = present_calls(rows, sample_order)
        input_summaries.append((label, path, len(rows), len(sites), len(calls), values))
        caller_rows.extend(rows)

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    os.makedirs(os.path.dirname(args.summary), exist_ok=True)

    header = sample_order + META
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in caller_rows:
            writer.writerow({field: row.get(field, "") for field in header})

    merged_calls, merged_sites, merged_values = present_calls(caller_rows, sample_order)

    ref_stats = None
    if args.reference_merged:
        ref_rows, ref_sample_cols = read_matrix(args.reference_merged, args.exact_names)
        ref_calls, ref_sites, ref_values = present_calls(ref_rows, ref_sample_cols)
        ref_stats = {
            "path": args.reference_merged,
            "rows": len(ref_rows),
            "sites": len(ref_sites),
            "calls": len(ref_calls),
            "md5": md5(args.reference_merged),
            "shared_calls": len(merged_calls & ref_calls),
            "new_only_calls": len(merged_calls - ref_calls),
            "reference_only_calls": len(ref_calls - merged_calls),
            "shared_sites": len(merged_sites & ref_sites),
            "new_only_sites": len(merged_sites - ref_sites),
            "reference_only_sites": len(ref_sites - merged_sites),
        }

    with open(args.summary, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["section", "metric", "value"])
        writer.writerow(["merged", "path", args.out])
        writer.writerow(["merged", "md5", md5(args.out)])
        writer.writerow(["merged", "rows", len(caller_rows)])
        writer.writerow(["merged", "sites", len(merged_sites)])
        writer.writerow(["merged", "present_calls", len(merged_calls)])
        for value, count in sorted(merged_values.items()):
            writer.writerow(["merged_value_counts", value, count])
        for label, path, rows, sites, calls, values in input_summaries:
            writer.writerow([label, "path", path])
            writer.writerow([label, "rows", rows])
            writer.writerow([label, "sites", sites])
            writer.writerow([label, "present_calls", calls])
            for value, count in sorted(values.items()):
                writer.writerow([f"{label}_value_counts", value, count])
        if ref_stats:
            for key, value in ref_stats.items():
                writer.writerow(["reference_comparison", key, value])

    print(f"wrote\t{args.out}")
    print(f"summary\t{args.summary}")


if __name__ == "__main__":
    main()

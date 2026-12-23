#!/usr/bin/env python3
"""Merge single-cell depths with or without bulk-derived sites."""

import argparse
import csv
from pathlib import Path


def read_sequoia_matrix(path):
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        header = next(reader)
        rows = [row for row in reader if row]
    return header, rows


def write_sequoia_matrix(path, header, rows):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def site_id_from_raw(row):
    chrom = row["CHROM"]
    if chrom.startswith("chr"):
        chrom = chrom[3:]
    return "_".join([chrom, row["POS"], row["REF"], row["ALT"]])


def read_bulk_site_ids(*paths):
    site_ids = set()
    for path in paths:
        if not path:
            raise SystemExit("ERROR: missing required bulk exclusion path")
        p = Path(path)
        if not p.exists():
            raise SystemExit(f"ERROR: missing required bulk exclusion file: {p}")
        with open(p, newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            required = {"CHROM", "POS", "REF", "ALT"}
            if not required.issubset(reader.fieldnames or []):
                raise SystemExit(f"ERROR: {p} is missing CHROM/POS/REF/ALT columns")
            for row in reader:
                site_ids.add(site_id_from_raw(row))
    return site_ids


def merge_label_matrices(work_dir, labels, suffix):
    header = None
    row_strings = set()
    for label in labels:
        path = work_dir / "input" / f"{label}_{suffix}.tsv"
        this_header, rows = read_sequoia_matrix(path)
        if header is None:
            header = this_header
        elif this_header != header:
            raise SystemExit(f"ERROR: sample columns differ in {path}")
        for row in rows:
            row_strings.add("\t".join(row))
    merged_rows = [row_string.split("\t") for row_string in sorted(row_strings)]
    return header, merged_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", required=True)
    parser.add_argument("--labels", nargs="+", required=True)
    parser.add_argument("--bulk-totaldepth")
    parser.add_argument("--bulk-variantdepth")
    parser.add_argument("--include-bulk", action="store_true")
    args = parser.parse_args()

    work_dir = Path(args.work_dir)
    if args.include_bulk:
        if "bulk" not in args.labels:
            parser.error("--include-bulk requires the bulk depth matrices")
    else:
        bulk_sites = read_bulk_site_ids(args.bulk_totaldepth, args.bulk_variantdepth)

    for suffix in ["totaldepth", "variantdepth"]:
        header, merged_rows = merge_label_matrices(work_dir, args.labels, suffix)
        if args.include_bulk:
            write_sequoia_matrix(work_dir / "input" / f"allcallers_{suffix}.tsv", header, merged_rows)
            continue
        write_sequoia_matrix(work_dir / "input" / f"3callers_{suffix}.tsv", header, merged_rows)

        nobulk_rows = [row for row in merged_rows if row[0] not in bulk_sites]
        write_sequoia_matrix(
            work_dir / "input" / f"3callersnobulk_{suffix}.tsv",
            header,
            nobulk_rows,
        )

        print(f"{suffix}: 3callers_rows={len(merged_rows)}")
        print(f"{suffix}: bulk_excluded_rows={len(merged_rows) - len(nobulk_rows)}")
        print(f"{suffix}: 3callersnobulk_rows={len(nobulk_rows)}")


if __name__ == "__main__":
    main()

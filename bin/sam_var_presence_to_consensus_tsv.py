#!/usr/bin/env python3
"""Convert historical var_presence.tsv matrices to long consensus TSV input."""

import argparse
import csv
import re
import sys


PRIMARY_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def normalize_cell_name(sample):
    match = re.search(r"(\d+_sc_\d+)", sample)
    if match:
        return match.group(1)
    return sample


def is_snv(ref, alt):
    return len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--var-presence", required=True, help="Input var_presence.tsv")
    parser.add_argument("--out", required=True, help="Output long TSV")
    parser.add_argument("--caller", default="scan2", help="Caller label")
    parser.add_argument("--present-value", default="1", help="Value treated as present")
    parser.add_argument("--primary-only", action="store_true", help="Keep chr1-22/chrX/chrY only")
    parser.add_argument("--snv-only", action="store_true", help="Keep single-nucleotide REF/ALT only")
    parser.add_argument('--historical-cell-names', action='store_true')
    args = parser.parse_args()

    with open(args.var_presence, newline="") as inf:
        reader = csv.DictReader(inf, delimiter="\t")
        if not reader.fieldnames:
            raise SystemExit("ERROR: input has no header")

        required = ["CHROM", "POS", "REF", "ALT"]
        missing = [c for c in required if c not in reader.fieldnames]
        if missing:
            raise SystemExit(f"ERROR: missing required columns: {','.join(missing)}")

        sample_cols = [c for c in reader.fieldnames if c not in required]
        cells = [normalize_cell_name(c) if args.historical_cell_names else c for c in sample_cols]
        if len(set(cells)) != len(cells):
            raise SystemExit("ERROR: duplicate cell identities after SCAN2 name normalization")
        if not sample_cols:
            raise SystemExit("ERROR: no sample columns found")

        with open(args.out, "w", newline="") as outf:
            writer = csv.writer(outf, delimiter="\t", lineterminator="\n")
            writer.writerow(["CHROM", "POS", "REF", "ALT", "CELL", "CALLER", "PASS", "STATE", "DEPTH"])

            rows_seen = 0
            calls_written = 0
            for row in reader:
                rows_seen += 1
                chrom = row["CHROM"]
                ref = row["REF"]
                alt = row["ALT"]
                if args.primary_only and chrom not in PRIMARY_CHROMS:
                    continue
                if args.snv_only and not is_snv(ref, alt):
                    continue

                for sample in sample_cols:
                    if row.get(sample, "") == args.present_value:
                        writer.writerow([
                            chrom,
                            row["POS"],
                            ref,
                            alt,
                            normalize_cell_name(sample) if args.historical_cell_names else sample,
                            args.caller,
                            "1",
                            f"var_presence={args.present_value}",
                            "",
                        ])
                        calls_written += 1

    print(f"rows_seen\t{rows_seen}", file=sys.stderr)
    print(f"sample_columns\t{len(sample_cols)}", file=sys.stderr)
    print(f"calls_written\t{calls_written}", file=sys.stderr)


if __name__ == "__main__":
    main()

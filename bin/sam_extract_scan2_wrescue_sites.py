#!/usr/bin/env python3
"""Extract no-indel SCAN2 rescue sites for historical bam-readcount workflow."""

import argparse
import csv
from collections import OrderedDict
from pathlib import Path


PRIMARY_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def as_bool(value):
    return str(value).strip().upper() == "TRUE"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rescued-muts", required=True)
    parser.add_argument("--out-prefix", required=True)
    parser.add_argument("--primary-only", action="store_true")
    args = parser.parse_args()

    sites = OrderedDict()
    rows_seen = 0
    rows_kept = 0

    with open(args.rescued_muts, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        required = ["chr", "pos", "refnt", "altnt", "muttype", "pass", "rescue"]
        missing = [field for field in required if field not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(f"ERROR: missing required columns: {','.join(missing)}")

        for row in reader:
            rows_seen += 1
            chrom = row["chr"]
            pos = row["pos"]
            ref = row["refnt"]
            alt = row["altnt"]

            if args.primary_only and chrom not in PRIMARY_CHROMS:
                continue
            if row["muttype"] != "snv":
                continue
            if len(ref) != 1 or len(alt) != 1:
                continue
            if ref not in "ACGT" or alt not in "ACGT":
                continue
            if not (as_bool(row["pass"]) or as_bool(row["rescue"])):
                continue

            sites.setdefault((chrom, pos, ref, alt), None)
            rows_kept += 1

    onebased = f"{args.out_prefix}.1based.list"
    intervals = f"{args.out_prefix}.1based.intervals.list"
    regions = f"{args.out_prefix}.regions.list"
    bed = f"{args.out_prefix}.bed"
    refalt = f"{args.out_prefix}.no_indels.refalt.list"
    Path(onebased).parent.mkdir(parents=True, exist_ok=True)

    with open(onebased, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for chrom, pos, _ref, _alt in sites:
            writer.writerow([chrom, pos])

    with open(intervals, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for chrom, pos, _ref, _alt in sites:
            writer.writerow([chrom, pos, pos])

    with open(regions, "w", newline="") as out:
        for chrom, pos, _ref, _alt in sites:
            out.write(f"{chrom}:{pos}-{pos}\n")

    with open(bed, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for chrom, pos, _ref, _alt in sites:
            pos_int = int(pos)
            writer.writerow([chrom, pos_int - 1, pos_int])

    with open(refalt, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["CHROM", "POS", "REF", "ALT"])
        for chrom, pos, ref, alt in sites:
            writer.writerow([chrom, pos, ref, alt])

    print(f"rows_seen\t{rows_seen}")
    print(f"rows_kept_before_site_dedup\t{rows_kept}")
    print(f"unique_sites\t{len(sites)}")
    print(f"onebased\t{onebased}")
    print(f"intervals\t{intervals}")
    print(f"regions\t{regions}")
    print(f"bed\t{bed}")
    print(f"refalt\t{refalt}")


if __name__ == "__main__":
    main()

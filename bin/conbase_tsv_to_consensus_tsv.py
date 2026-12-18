#!/usr/bin/env python3
import argparse
import csv


PRESENT_STATES = {
    "HET-C1",
    "HET-C2",
    "HET-C3",
    "HOM-C1",
    "HOM-C2",
    "HOM-C3",
}


def parse_cell_value(value):
    raw = (value or "").strip()
    if not raw:
        return "", "", 0
    if ":" in raw:
        state, depth = raw.split(":", 1)
    else:
        state, depth = raw, ""
    present = 1 if state in PRESENT_STATES else 0
    return state, depth, present


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-tsv", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--passing-only", action="store_true")
    args = ap.parse_args()

    with open(args.in_tsv, newline="") as f, open(args.out, "w", newline="") as w:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames or []
        cell_cols = [c for c in fields if c.endswith(":DP")]

        writer = csv.writer(w, delimiter="\t")
        writer.writerow(["CHROM", "POS", "REF", "ALT", "CELL", "CALLER", "PASS", "STATE", "DEPTH"])

        for row in reader:
            chrom = (row.get("CHROM") or "").strip()
            pos = (row.get("POS") or "").strip()
            ref = (row.get("REF") or "").strip()
            alt = (row.get("ALT") or "").strip()
            if not chrom or not pos or not ref or not alt:
                continue

            for col in cell_cols:
                cell = col[:-3]
                state, depth, present = parse_cell_value(row.get(col))
                if args.passing_only and not present:
                    continue
                writer.writerow([chrom, pos, ref, alt, cell, "conbase", present, state, depth])


if __name__ == "__main__":
    main()

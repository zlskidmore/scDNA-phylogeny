#!/usr/bin/env python3
import argparse
import csv
from collections import defaultdict


def parse_call_tsv(path, caller_name, expected=None):
    calls = set()
    with open(path, newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        fields = rows.fieldnames or []
        keys = ["CHROM", "POS", "REF", "ALT", "CELL"]
        if not set(keys + ["PASS"]).issubset(fields) or len(fields) != len(set(fields)):
            raise ValueError(f"{caller_name}: expected a normalized call table with CELL and PASS")
        for row in rows:
            if None in row or any(not (row[k] or "").strip() for k in keys):
                raise ValueError(f"{path}: malformed call at line {rows.line_num}")
            if expected is not None and row["CELL"] not in expected:
                raise ValueError(f"{caller_name}: cell {row['CELL']!r} is absent from the samplesheet")
            flag = (row["PASS"] or "").strip().lower()
            if flag in {"0", "false", "f", "fail", "failed"}:
                continue
            if flag not in {"1", "true", "t", "pass"}:
                raise ValueError(f"{path}: invalid PASS at line {rows.line_num}")
            if int(row["POS"]) < 1:
                raise ValueError(f"{path}: invalid position at line {rows.line_num}")
            calls.add(tuple(row[k] for k in keys))
    return calls


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan2", nargs="*", default=[])
    ap.add_argument("--hc", nargs="*", default=[])
    ap.add_argument("--samplesheet")
    ap.add_argument("--conbase", required=True)
    ap.add_argument("--out-consensus", required=True)
    ap.add_argument("--out-missed", required=True)
    ap.add_argument("--out-summary", required=True)
    args = ap.parse_args()

    expected = None
    if args.samplesheet:
        with open(args.samplesheet, newline="") as stream:
            expected = {row["cell_id"].strip() for row in csv.DictReader(stream)}
        if not expected or "" in expected:
            ap.error("Expected nonempty cell IDs in the samplesheet")

    scan2_calls = set()
    for p in args.scan2:
        scan2_calls |= parse_call_tsv(p, "scan2", expected)

    hc_calls = set()
    for p in args.hc:
        hc_calls |= parse_call_tsv(p, "hc", expected)

    conbase_calls = parse_call_tsv(args.conbase, "conbase", expected)

    truth_calls = scan2_calls | hc_calls | conbase_calls

    with open(args.out_consensus, "w", newline="") as w:
        ww = csv.writer(w, delimiter="\t", lineterminator="\n")
        ww.writerow(
            [
                "CHROM",
                "POS",
                "REF",
                "ALT",
                "CELL",
                "present_or_truth",
                "from_conbase",
                "from_scan2",
                "from_hc",
            ]
        )
        for k in sorted(truth_calls):
            ww.writerow(
                [
                    k[0],
                    k[1],
                    k[2],
                    k[3],
                    k[4],
                    1,
                    int(k in conbase_calls),
                    int(k in scan2_calls),
                    int(k in hc_calls),
                ]
            )

    missed = {
        "conbase": len([k for k in truth_calls if k not in conbase_calls]),
        "scan2": len([k for k in truth_calls if k not in scan2_calls]),
        "hc": len([k for k in truth_calls if k not in hc_calls]),
    }
    total = len(truth_calls)

    with open(args.out_missed, "w", newline="") as w:
        ww = csv.writer(w, delimiter="\t", lineterminator="\n")
        ww.writerow(["caller", "missed_count", "missed_fraction"])
        for c in ["conbase", "scan2", "hc"]:
            frac = (missed[c] / total) if total else 0.0
            ww.writerow([c, missed[c], f"{frac:.4f}"])

    with open(args.out_summary, "w", newline="") as w:
        ww = csv.writer(w, delimiter="\t", lineterminator="\n")
        ww.writerow(["metric", "value"])
        ww.writerow(["truth_call_count", total])
        ww.writerow(["conbase_call_count", len(conbase_calls)])
        ww.writerow(["scan2_call_count", len(scan2_calls)])
        ww.writerow(["hc_call_count", len(hc_calls)])


if __name__ == "__main__":
    main()

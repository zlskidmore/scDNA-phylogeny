#!/usr/bin/env python3
import argparse
import csv
from collections import defaultdict


def parse_call_tsv(path, caller_name):
    """
    Supports two schemas:
    1) long: CHROM POS REF ALT CELL CALLER PASS
    2) conbase-wide: CHROM POS REF ALT ... <cell:DP columns>
    Returns set of (chrom,pos,ref,alt,cell)
    """
    calls = set()
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        fields = r.fieldnames or []

        long_ok = all(k in fields for k in ["CHROM", "POS", "REF", "ALT", "CELL"])
        wide_cells = [c for c in fields if c.endswith(":DP")]

        if long_ok:
            for row in r:
                p = str(row.get("PASS", "1")).strip().lower()
                pass_ok = p not in {"0", "false", "f", "fail", "failed"}
                if not pass_ok:
                    continue
                calls.add((row["CHROM"], row["POS"], row["REF"], row["ALT"], row["CELL"]))
            return calls

        if wide_cells:
            for row in r:
                for c in wide_cells:
                    raw = (row.get(c) or "").strip()
                    if not raw:
                        continue
                    try:
                        dp = float(raw.split(":", 1)[0])
                    except Exception:
                        try:
                            dp = float(raw)
                        except Exception:
                            dp = 0.0
                    if dp > 0:
                        calls.add((row["CHROM"], row["POS"], row["REF"], row["ALT"], c.replace(":DP", "")))
            return calls

    return calls


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--scan2", nargs="*", default=[])
    ap.add_argument("--hc", nargs="*", default=[])
    ap.add_argument("--conbase", required=True)
    ap.add_argument("--out-consensus", required=True)
    ap.add_argument("--out-missed", required=True)
    ap.add_argument("--out-summary", required=True)
    args = ap.parse_args()

    scan2_calls = set()
    for p in args.scan2:
        scan2_calls |= parse_call_tsv(p, "scan2")

    hc_calls = set()
    for p in args.hc:
        hc_calls |= parse_call_tsv(p, "hc")

    conbase_calls = parse_call_tsv(args.conbase, "conbase")

    truth_calls = scan2_calls | hc_calls | conbase_calls

    with open(args.out_consensus, "w", newline="") as w:
        ww = csv.writer(w, delimiter="\t")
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
        ww = csv.writer(w, delimiter="\t")
        ww.writerow(["caller", "missed_count", "missed_fraction"])
        for c in ["conbase", "scan2", "hc"]:
            frac = (missed[c] / total) if total else 0.0
            ww.writerow([c, missed[c], f"{frac:.4f}"])

    with open(args.out_summary, "w", newline="") as w:
        ww = csv.writer(w, delimiter="\t")
        ww.writerow(["metric", "value"])
        ww.writerow(["truth_call_count", total])
        ww.writerow(["conbase_call_count", len(conbase_calls)])
        ww.writerow(["scan2_call_count", len(scan2_calls)])
        ww.writerow(["hc_call_count", len(hc_calls)])


if __name__ == "__main__":
    main()

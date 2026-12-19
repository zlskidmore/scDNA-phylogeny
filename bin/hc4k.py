"""Recover the four-column HC site list from a normal-annotated MT9 table."""
import csv
import math
import sys


def number(value):
    return math.nan if value in ("", "NA", "NaN", "None") else float(value)


def keep(row):
    if not (number(row["N.cov"]) > 14 and number(row["N.VAF"]) < 0.1):
        return False
    if number(row["alt_count"]) == 0:
        return True
    delta = abs(number(row["ref_mapq_brc"]) - number(row["alt_mapq_brc"]))
    return delta < 5 and number(row["alt_ppairs"]) > 0.9


if __name__ == "__main__":
    keys = ["CHROM", "POS", "REF", "ALT"]
    required = keys + ["N.cov", "N.VAF", "alt_count", "ref_mapq_brc", "alt_mapq_brc", "alt_ppairs"]
    with open(sys.argv[1], newline="") as source, open(sys.argv[2], "w", newline="") as output:
        rows = csv.DictReader(source, delimiter="\t")
        if not set(required).issubset(rows.fieldnames or []):
            sys.exit("Supply the normal-annotated MT9 table with BRC mapping qualities and pair fractions")
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(keys)
        for row in rows:
            if keep(row):
                writer.writerow([row[k] for k in keys])

#!/usr/bin/env python3
import argparse
import csv

PRIMARY = {f'chr{i}' for i in range(1, 23)} | {'chrX', 'chrY'}


def main():
    ap = argparse.ArgumentParser(description='Keep only primary chromosomes from normalized HC historical TSV.')
    ap.add_argument('--input', required=True)
    ap.add_argument('--output', required=True)
    ap.add_argument('--summary', required=True)
    args = ap.parse_args()

    total = kept = dropped = 0
    kept_sites = set()
    dropped_chrom_counts = {}

    with open(args.input, newline='') as f, open(args.output, 'w', newline='') as w:
        reader = csv.DictReader(f, delimiter='\t')
        writer = csv.DictWriter(w, fieldnames=reader.fieldnames, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in reader:
            total += 1
            chrom = row['CHROM']
            if chrom in PRIMARY:
                kept += 1
                kept_sites.add((row['CHROM'], row['POS'], row['REF'], row['ALT']))
                writer.writerow(row)
            else:
                dropped += 1
                dropped_chrom_counts[chrom] = dropped_chrom_counts.get(chrom, 0) + 1

    with open(args.summary, 'w', newline='') as w:
        writer = csv.writer(w, delimiter='\t', lineterminator='\n')
        writer.writerow(['metric', 'value'])
        writer.writerow(['input_cell_calls', total])
        writer.writerow(['kept_primary_cell_calls', kept])
        writer.writerow(['dropped_nonprimary_cell_calls', dropped])
        writer.writerow(['kept_primary_sites', len(kept_sites)])
        writer.writerow(['primary_chromosomes', ','.join(sorted(PRIMARY, key=lambda c: (c not in {"chrX", "chrY"}, int(c[3:]) if c[3:].isdigit() else 99, c)))])
        writer.writerow([])
        writer.writerow(['dropped_chromosome', 'cell_call_count'])
        for chrom, count in sorted(dropped_chrom_counts.items(), key=lambda kv: (-kv[1], kv[0])):
            writer.writerow([chrom, count])


if __name__ == '__main__':
    main()

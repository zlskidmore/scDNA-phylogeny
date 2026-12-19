"""Reproduce BED and one-based lists from ordered caller-specific SNVs."""
import csv
import sys

with open(sys.argv[1]) as source, open('targets.bed', 'w') as bed, open('positions.tsv', 'w') as sites:
    reader = csv.DictReader(source, delimiter='\t')
    if reader.fieldnames != ['CHROM', 'POS', 'REF', 'ALT']:
        sys.exit('Expected CHROM, POS, REF and ALT columns in order')
    for row in reader:
        chrom, pos = row['CHROM'], int(row['POS'])
        if pos < 1 or not chrom or any(row[key] not in set('ACGT') for key in ('REF', 'ALT')):
            sys.exit(f'Invalid SNV at line {reader.line_num}')
        print(chrom, pos - 1, pos, sep='\t', file=bed)
        print(chrom, pos, sep='\t', file=sites)

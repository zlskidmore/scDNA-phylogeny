"""Reproduce BED and one-based lists from ordered caller-specific SNVs."""
import csv
import sys

# The original HC bulk run used one-based singleton intervals.
one_based = '--one-based' in sys.argv[2:]
target = 'targets.list' if one_based else 'targets.bed'
with open(sys.argv[1]) as source, open(target, 'w') as bed, open('positions.tsv', 'w') as sites:
    reader = csv.DictReader(source, delimiter='\t')
    fields = reader.fieldnames or []
    if '--mt9' in sys.argv[2:]:
        fields = fields[:4]
    if fields != ['CHROM', 'POS', 'REF', 'ALT']:
        sys.exit('Expected CHROM, POS, REF and ALT columns in order')
    for row in reader:
        chrom, pos = row['CHROM'], int(row['POS'])
        if pos < 1 or not chrom or any(row[key] not in set('ACGT') for key in ('REF', 'ALT')):
            sys.exit(f'Invalid SNV at line {reader.line_num}')
        print(chrom, pos if one_based else pos - 1, pos, sep='\t', file=bed)
        print(chrom, pos, sep='\t', file=sites)

"""Validate paired Sequoia matrices. Their header omits the site ID field."""
import csv
import sys
from itertools import zip_longest

with open(sys.argv[1]) as nr, open(sys.argv[2]) as nv:
    total, alt = (csv.reader(f, delimiter='\t') for f in (nr, nv))
    cells = next(total)
    if not cells or cells != next(alt) or len(set(cells)) != len(cells):
        sys.exit('Nonunique or mismatched NR/NV columns')
    seen = set()
    for i, (a,b) in enumerate(zip_longest(total, alt), 2):
        if not a or not b or len(a) != len(cells)+1 or len(a) != len(b) or a[0] != b[0] or a[0] in seen:
            sys.exit(f'Missing, duplicate or mismatched site at line {i}')
        seen.add(a[0])
        if any(not 0 <= int(v) <= int(r) for r,v in zip(a[1:], b[1:])):
            sys.exit(f'Invalid allele depth at line {i}')
    if not seen:
        sys.exit('No variants')
    print(f'{len(seen)} sites, {len(cells)} cells')

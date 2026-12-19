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
    autosomes = {str(j) for j in range(1, 23)}
    has_autosome = has_xy = False
    for i, (a,b) in enumerate(zip_longest(total, alt), 2):
        if not a or not b or len(a) != len(cells)+1 or len(a) != len(b) or a[0] != b[0] or a[0] in seen:
            sys.exit(f'Missing, duplicate or mismatched site at line {i}')
        seen.add(a[0])
        chrom = a[0].split('_', 1)[0].removeprefix('chr')
        has_xy |= chrom in ('X', 'Y')
        has_autosome |= chrom in autosomes
        if any(not 0 <= int(v) <= int(r) for r,v in zip(a[1:], b[1:])):
            sys.exit(f'Invalid allele depth at line {i}')
    if not seen:
        sys.exit('No variants')
    if '--sequoia' in sys.argv[3:] and not (has_autosome and has_xy):
        sys.exit('Sequoia needs both autosomal and X or Y sites to infer sex from depth')
    print(f'{len(seen)} sites, {len(cells)} cells')

"""Select and validate paired tree depths. Headers omit the site ID field."""
import argparse
import csv
import sys
from itertools import zip_longest
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('nr', type=Path)
parser.add_argument('nv', type=Path)
parser.add_argument('--output-dir', type=Path, required=True)
parser.add_argument('--sequoia', action='store_true')
args = parser.parse_args()

autosomes = {str(j) for j in range(1, 23)}
chromosomes = autosomes | {'X', 'Y'}
args.output_dir.mkdir(parents=True, exist_ok=True)
with (
    args.nr.open() as nr,
    args.nv.open() as nv,
    (args.output_dir / args.nr.name).open('x', newline='') as nr_out,
    (args.output_dir / args.nv.name).open('x', newline='') as nv_out,
):
    total, alt = (csv.reader(f, delimiter='\t') for f in (nr, nv))
    depths, variants = (csv.writer(f, delimiter='\t', lineterminator='\n') for f in (nr_out, nv_out))
    cells = next(total, [])
    if not cells or cells != next(alt, []) or len(set(cells)) != len(cells):
        sys.exit('Nonunique or mismatched NR/NV columns')
    depths.writerow(cells)
    variants.writerow(cells)
    seen = set()
    retained = set()
    skipped = 0
    for i, (a, b) in enumerate(zip_longest(total, alt), 2):
        if not a or not b or len(a) != len(cells)+1 or len(a) != len(b) or a[0] != b[0] or a[0] in seen:
            sys.exit(f'Missing, duplicate or mismatched site at line {i}')
        seen.add(a[0])
        # Split from the right because alternate contig names can contain underscores.
        fields = a[0].rsplit('_', 3)
        if len(fields) != 4:
            sys.exit(f'Expected CHROM_POS_REF_ALT at line {i}')
        chrom = fields[0].removeprefix('chr')
        if chrom not in chromosomes:
            skipped += 1
            continue
        if any(not 0 <= int(v) <= int(r) for r, v in zip(a[1:], b[1:])):
            sys.exit(f'Invalid allele depth at line {i}')
        retained.add(chrom)
        depths.writerow(a)
        variants.writerow(b)
    if not retained:
        sys.exit('No variants on chromosomes 1-22, X or Y')
    if args.sequoia and not (retained & autosomes and retained & {'X', 'Y'}):
        sys.exit('Sequoia needs both autosomal and X or Y sites to infer sex from depth')
    print(f'{len(seen) - skipped} sites, {len(cells)} cells, {skipped} excluded by chromosome')

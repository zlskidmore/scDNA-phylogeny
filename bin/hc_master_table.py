"""Join HC candidates to the two bulk count tables without filtering sites."""
import argparse
import csv

CANDIDATE = ['CHROM', 'POS', 'REF', 'ALT', 'ncells']
DEPTH = ['cov', 'A', 'C', 'T', 'G', 'N']
HEADER = CANDIDATE + [f'{role}-{field}' for role in ('T', 'N') for field in DEPTH + ['VAF']]


def read_rows(path, header):
    with open(path, newline='') as stream:
        rows = csv.reader(stream, delimiter='\t')
        if next(rows, None) != header:
            raise ValueError(f'{path}: expected columns {header}')
        for row in rows:
            if len(row) != len(header) or not row[0] or int(row[1]) < 1:
                raise ValueError(f'{path}: invalid row {rows.line_num}')
            yield row


def read_counts(path):
    counts = {}
    for chrom, pos, *values in read_rows(path, ['CHROM', 'POS'] + DEPTH):
        key = chrom, int(pos)
        if key in counts:
            raise ValueError(f'{path}: duplicate counts at {chrom}:{pos}')
        depths = list(map(int, values))
        if min(depths) < 0:
            raise ValueError(f'{path}: negative depth at {chrom}:{pos}')
        counts[key] = depths
    return counts


def build(candidates, tumor, normal, output):
    tables = [('tumor', read_counts(tumor)), ('normal', read_counts(normal))]
    rows = list(read_rows(candidates, CANDIDATE))
    seen = set()
    # The archived R export sorted POS as text, including within a chromosome.
    rows.sort(key=lambda row: row[:4])
    with open(output, 'w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(HEADER)
        for row in rows:
            chrom, pos, ref, alt, ncells = row
            key = chrom, int(pos)
            if key in seen:
                raise ValueError(f'Duplicate candidate position {chrom}:{pos}')
            seen.add(key)
            if alt not in DEPTH[1:5] or ref not in DEPTH[1:5] or ref == alt or int(ncells) < 0:
                raise ValueError(f'Invalid HC candidate at {chrom}:{pos}')
            for role, table in tables:
                if key not in table:
                    raise ValueError(f'Missing {role} counts at {chrom}:{pos}')
                depths = table[key]
                vaf = depths[DEPTH.index(alt)] / depths[0] if depths[0] else -0.1
                row.extend(depths)
                row.append(format(vaf, '.15g'))
            writer.writerow(row)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ('candidates', 'tumor', 'normal', 'out'):
        parser.add_argument('--' + option, required=True)
    args = parser.parse_args()
    build(args.candidates, args.tumor, args.normal, args.out)

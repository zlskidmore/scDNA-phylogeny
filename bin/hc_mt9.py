"""Select HC MT9 candidates from a single donor's master table."""
import argparse
import bisect
import csv
import gzip
from collections import defaultdict

from hc_master_table import HEADER, read_rows


def blacklist(path):
    intervals = defaultdict(list)
    with open(path, 'rb') as raw:
        compressed = raw.read(2) == b'\x1f\x8b'
    with (gzip.open if compressed else open)(path, 'rt') as bed:
        for line in bed:
            if not line.strip() or line.startswith(('#', 'track ', 'browser ')):
                continue
            chrom, start, end = line.split()[:3]
            start, end = int(start), int(end)
            if not 0 <= start < end:
                raise ValueError(f'Invalid BED interval {line.strip()}')
            intervals[chrom].append((start, end))

    edges = defaultdict(list)
    for chrom, spans in intervals.items():
        bounds = edges[chrom]
        for start, end in sorted(spans):
            if bounds and start <= bounds[-1]:
                bounds[-1] = max(end, bounds[-1])
            else:
                bounds.extend([start, end])
    return edges


def select(master, bed, output, tumor_depth, normal_depth, tumor_vaf, normal_vaf):
    if min(tumor_depth, normal_depth) < 1 or not (0 <= tumor_vaf <= 1 and 0 <= normal_vaf <= 1):
        raise ValueError('Expected positive depth limits and VAF limits in [0, 1]')
    edges = blacklist(bed)
    # POS is sorted as text. Even a rejected predecessor counts for adjacency.
    sites = {(r[0], int(r[1])) for r in read_rows(master, HEADER)}
    with open(output, 'w', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow([field.replace('-', '.') for field in HEADER])
        for row in read_rows(master, HEADER):
            chrom, pos = row[0], int(row[1])
            if (chrom, pos - 1) in sites or bisect.bisect_left(edges[chrom], pos) % 2:
                continue
            if not (0 < int(row[5]) <= tumor_depth and 0 < int(row[12]) <= normal_depth):
                continue
            if not (0 <= float(row[11]) <= tumor_vaf and 0 <= float(row[18]) <= normal_vaf):
                continue
            if all(int(count) > 0 for count in row[6:10] + row[13:17]):
                continue
            writer.writerow(row)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('master', 'blacklist', 'out'):
        parser.add_argument('--' + name, required=True)
    for role in ('tumor', 'normal'):
        parser.add_argument(f'--max-{role}-depth', type=int, required=True)
        parser.add_argument(f'--max-{role}-vaf', type=float, required=True)
    args = parser.parse_args()
    select(args.master, args.blacklist, args.out, args.max_tumor_depth,
           args.max_normal_depth, args.max_tumor_vaf, args.max_normal_vaf)

"""Emit master-table support and four-column recount targets from HC PASS SNPs."""
import argparse
import csv

from hc_cohort_p21_filter_to_tsv import as_float, as_int, open_text, parse_format, parse_info
from filter_hc_historical_primary_chroms import PRIMARY


def candidates(lines):
    samples = None
    seen = set()
    for line in lines:
        if line.startswith('##') or not line.strip():
            continue
        fields = line.rstrip('\r\n').split('\t')
        if fields[0] == '#CHROM':
            samples = fields[9:]
            if len(set(samples)) != len(samples) or len(samples) < 2 or not all(samples):
                raise ValueError('Expected at least two distinct VCF samples')
            continue
        if samples is None or len(fields) != 9 + len(samples):
            raise ValueError('Missing VCF sample header or inconsistent sample columns')
        chrom, pos, _, ref, alt, _, filters, info, fmt = fields[:9]
        if chrom not in PRIMARY or filters not in ('PASS', '.'):
            continue
        if ref not in {'A', 'C', 'G', 'T'} or alt not in {'A', 'C', 'G', 'T'} or ref == alt:
            continue
        if not as_float(parse_info(info).get('QD'), 0) >= 6:
            continue

        # Historical P21 used GQ for site selection but left low-GQ GTs intact.
        ncells = qualifying = 0
        for sample in fields[9:]:
            call = parse_format(fmt, sample)
            if call.get('GT') not in {'0/1', '0|1', '1/0', '1|0'}:
                continue
            ad = call.get('AD', '').split(',')
            if as_int(call.get('DP'), 0) < 6 or len(ad) < 2 or as_int(ad[1], 0) < 3:
                continue
            ncells += 1
            if as_int(call.get('GQ'), 0) >= 30:
                qualifying += 1
        if qualifying >= 2:
            key = (chrom, int(pos), ref, alt)
            if key in seen:
                raise ValueError(f'Duplicate candidate: {key}')
            seen.add(key)
            yield key, ncells
    if samples is None:
        raise ValueError('Missing VCF sample header')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--vcf', required=True)
    parser.add_argument('--out', required=True)
    parser.add_argument('--sites', required=True)
    args = parser.parse_args()
    with open_text(args.vcf) as source, open(args.out, 'w', newline='') as output, open(args.sites, 'w', newline='') as targets:
        counts = csv.writer(output, delimiter='\t', lineterminator='\n')
        sites = csv.writer(targets, delimiter='\t', lineterminator='\n')
        header = ['CHROM', 'POS', 'REF', 'ALT']
        counts.writerow(header + ['ncells'])
        sites.writerow(header)
        for key, n in candidates(source):
            counts.writerow((*key, n))
            sites.writerow(key)


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
import argparse
import csv
import gzip
import os
from collections import defaultdict


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path, 'r')


def parse_info(info):
    out = {}
    for tok in info.split(';'):
        if '=' in tok:
            k, v = tok.split('=', 1)
            out[k] = v
    return out


def parse_format(fmt, sample):
    keys = fmt.split(':')
    vals = sample.split(':')
    return {k: vals[i] for i, k in enumerate(keys) if i < len(vals)}


def as_float(x, default=None):
    try:
        if x in (None, '', '.'):
            return default
        return float(x)
    except (TypeError, ValueError):
        return default


def as_int(x, default=None):
    try:
        if x in (None, '', '.'):
            return default
        return int(float(x))
    except (TypeError, ValueError):
        return default


def normalize_gt(gt):
    return gt or './.'


def is_nonref(gt):
    gt = normalize_gt(gt)
    return gt not in {'./.', '.|.', '0/0', '0|0'}


def is_hom_alt(gt):
    return normalize_gt(gt) in {'1/1', '1|1'}


def clean_cell(sample_name, donor):
    if donor and donor + "_sc_" in sample_name:
        return donor + "_sc_" + sample_name.split(donor + "_sc_", 1)[1].split(".")[0]
    return sample_name


def main():
    ap = argparse.ArgumentParser(description='Apply historical P21/Ajay-style HC cohort VCF filters and emit long TSV.')
    ap.add_argument('--vcf', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--summary', required=True)
    ap.add_argument('--called-in-min', type=int, default=2)
    ap.add_argument('--gq-min', type=int, default=30)
    ap.add_argument('--qd-min', type=float, default=6.0)
    ap.add_argument('--dp-min', type=int, default=6)
    ap.add_argument('--var-min', type=int, default=3)
    ap.add_argument('--skip-multi-alt', action='store_true', default=True)
    ap.add_argument('--keep-hom-alt', action='store_true')
    ap.add_argument('--historical-donor')
    ap.add_argument('--sample-map', nargs='+', default=[], help='sample_id:cell_id pairs')
    args = ap.parse_args()

    stats = defaultdict(int)
    retained_rows = []
    samples = []
    mapping = dict(pair.split(':', 1) for pair in args.sample_map)
    if len(mapping) != len(args.sample_map) or len(set(mapping.values())) != len(mapping):
        raise ValueError("Expected one-to-one sample and cell IDs")

    with open_text(args.vcf) as f:
        for line in f:
            if line.startswith('##'):
                continue
            if line.startswith('#CHROM'):
                header = line.rstrip('\n').split('\t')
                samples = header[9:]
                if mapping:
                    if sorted(samples) != sorted(mapping):
                        raise ValueError("Joint VCF samples differ from samplesheet")
                    samples = [mapping[name] for name in samples]
                continue
            if not line.strip():
                continue
            stats['records_seen'] += 1
            parts = line.rstrip('\n').split('\t')
            if not samples or len(parts) != 9 + len(samples):
                raise ValueError("Missing VCF header or malformed genotype columns")
            chrom, pos, _id, ref, alt_field, qual, filt, info, fmt = parts[:9]
            sample_fields = parts[9:]

            if args.skip_multi_alt:
                raw_alts = [a for a in alt_field.split(',') if a]
                if len(raw_alts) != 1:
                    stats['multi_alt_skipped'] += 1
                    continue
            alt = alt_field.split(',')[0]

            info_d = parse_info(info)
            qd = as_float(info_d.get('QD'))
            if qd is None or qd < args.qd_min:
                stats['qd_filtered'] += 1
                continue

            per_site_rows = []
            called_in = 0
            for sample_name, sample_data in zip(samples, sample_fields):
                fmt_d = parse_format(fmt, sample_data)
                gt = normalize_gt(fmt_d.get('GT'))

                if not args.keep_hom_alt and is_hom_alt(gt):
                    stats['hom_alt_no_called_samples'] += 1
                    continue
                if not is_nonref(gt):
                    continue

                dp = as_int(fmt_d.get('DP'))
                if dp is None or dp < args.dp_min:
                    stats['dp_filtered_samples'] += 1
                    continue

                ad = fmt_d.get('AD', '')
                ref_count = ''
                alt_count = None
                if ad:
                    ad_parts = ad.split(',')
                    if len(ad_parts) >= 2:
                        ref_count = as_int(ad_parts[0], '')
                        alt_count = as_int(ad_parts[1])
                if alt_count is None or alt_count < args.var_min:
                    stats['var_filtered_samples'] += 1
                    continue

                gq = as_int(fmt_d.get('GQ'))
                if gq is None or gq < args.gq_min:
                    stats['gq_filtered_samples'] += 1
                    continue

                called_in += 1
                per_site_rows.append([
                    chrom, pos, ref, alt, sample_name if mapping else clean_cell(sample_name, args.historical_donor), 'hc', 1, gt,
                    ref_count, alt_count, dp, gq, qd, qual, filt
                ])

            stats[f'called_in_{called_in}'] += 1
            if called_in < args.called_in_min:
                stats['called_in_filtered'] += 1
                continue
            retained_rows.extend(per_site_rows)
            stats['sites_retained'] += 1
            stats['cell_calls_retained'] += len(per_site_rows)

    if not samples:
        raise ValueError("Missing VCF sample header")
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, 'w', newline='') as w:
        writer = csv.writer(w, delimiter='\t', lineterminator="\n")
        writer.writerow(['CHROM','POS','REF','ALT','CELL','CALLER','PASS','GT','REF_COUNT','ALT_COUNT','DP','GQ','QD','QUAL','FILTER'])
        writer.writerows(retained_rows)

    os.makedirs(os.path.dirname(args.summary), exist_ok=True)
    with open(args.summary, 'w', newline='') as w:
        writer = csv.writer(w, delimiter='\t', lineterminator="\n")
        writer.writerow(['metric', 'value'])
        writer.writerow(['sample_count', len(samples)])
        writer.writerow(['called_in_min', args.called_in_min])
        writer.writerow(['gq_min', args.gq_min])
        writer.writerow(['qd_min', args.qd_min])
        writer.writerow(['dp_min', args.dp_min])
        writer.writerow(['var_min', args.var_min])
        writer.writerow(['skip_multi_alt', int(args.skip_multi_alt)])
        writer.writerow(['no_call_hom_alt', int(not args.keep_hom_alt)])
        for key in sorted(stats):
            writer.writerow([key, stats[key]])


if __name__ == '__main__':
    main()

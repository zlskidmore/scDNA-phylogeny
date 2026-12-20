"""Reproduce the historical normal pileup and bam-readcount annotations."""
import csv
import sys

FIELDS = ['ps_cov', 'ref_count', 'alt_count', 'ref_mapq', 'alt_mapq',
          'ref_mapq_brc', 'alt_mapq_brc', 'ref_ppairs', 'alt_ppairs']


def read_mapq(path):
    result = {}
    with open(path) as stream:
        for line in stream:
            chrom, pos, _, _, *bases = line.rstrip().split('\t')
            quality = {}
            for data in bases:
                allele, count, mean, *_ = data.split(':')
                quality[allele] = float(mean) if int(count) else None
            result[chrom, int(pos)] = quality
    return result


def pileup_stats(bam, chrom, pos, ref, alt):
    import numpy as np

    depth = 0
    qualities = {ref: [], alt: []}
    pairs = {ref: 0, alt: 0}
    for column in bam.pileup(chrom, pos - 1, pos, max_depth=10000000,
                             ignore_overlaps=False, ignore_orphans=False,
                             min_base_quality=0, min_mapping_quality=0):
        if column.pos != pos - 1:
            continue
        for read in column.pileups:
            if read.is_del or read.is_refskip:
                continue
            # Other bases contribute to coverage only.
            depth += 1
            alignment = read.alignment
            base = alignment.query_sequence[read.query_position]
            if base in qualities:
                qualities[base].append(alignment.mapping_quality)
                pairs[base] += alignment.is_proper_pair

    stats = {'ps_cov': depth}
    for label, base in [('ref', ref), ('alt', alt)]:
        count = len(qualities[base])
        stats[label + '_count'] = count
        stats[label + '_mapq'] = round(np.mean(qualities[base]), 2) if count else None
        stats[label + '_ppairs'] = round(pairs[base] / count, 2) if count else None
    return stats


def annotate(source, bam, brc, output):
    rows = csv.DictReader(source, delimiter='\t')
    writer = csv.DictWriter(output, fieldnames=rows.fieldnames + FIELDS,
                            delimiter='\t', lineterminator='\n')
    writer.writeheader()
    for row in rows:
        chrom, pos = row['CHROM'], int(row['POS'])
        ref, alt = row['REF'], row['ALT']
        quality = brc[chrom, pos]
        row.update(pileup_stats(bam, chrom, pos, ref, alt))
        row.update(ref_mapq_brc=quality[ref], alt_mapq_brc=quality[alt])
        writer.writerow(row)


if __name__ == '__main__':
    import pysam

    sites, alignment, counts, reference = sys.argv[1:]
    with open(sites) as source, pysam.AlignmentFile(alignment, 'rb', reference_filename=reference) as bam:
        annotate(source, bam, read_mapq(counts), sys.stdout)

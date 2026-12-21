"""Verify all replayed cell sets, including cells without passing calls."""
import csv
import json
import re
import sys
from pathlib import Path

from hc_cohort_p21_filter_to_tsv import clean_cell, open_text
from sam_var_presence_to_consensus_tsv import normalize_cell_name


def replay_map(donor, samples, cells, counts, sheet=None, historical=False):
    if sheet is not None:
        pairs = []
        for row in sheet:
            cell = row.get('cell_id')
            if row.get('donor_id') != donor or not cell:
                raise ValueError('Expected donor_id and cell_id for every replay cell')
            pairs.append((row.get('sample_id') or cell, cell))
    else:
        pairs = [(s, clean_cell(s, donor if historical else None)) for s in samples]
    if not pairs or any(not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', x) for pair in pairs for x in pair):
        raise ValueError('Missing or invalid replay sample or cell ID')
    ids = {cell for _, cell in pairs}
    if len(dict(pairs)) != len(pairs) or len(ids) != len(pairs):
        raise ValueError('Expected one-to-one replay sample and cell IDs')
    if sorted(samples) != sorted(dict(pairs)):
        raise ValueError('Replay VCF samples differ from samplesheet')
    scan = [normalize_cell_name(x) if historical else x for x in counts]
    if sorted(ids) != sorted(cells) or sorted(ids) != sorted(scan):
        raise ValueError('Replay cell IDs differ across HC, Conbase and SCAN2. Check --samplesheet and --historical_cell_names.')
    return sorted(f'{sample}:{cell}' for sample, cell in pairs)


if __name__ == '__main__':
    donor, vcf, historical = sys.argv[1:]
    with open('stats.json') as stream:
        cells = json.loads(stream.readline())['samples']
    with open_text(vcf) as stream:
        header = next((line for line in stream if line.startswith('#CHROM\t')), '')
    samples = header.rstrip('\r\n').split('\t')[9:]
    counts = [p.stem for p in Path('counts').glob('*.counts')]
    sheet = None
    if Path('cells.csv').exists():
        with open('cells.csv', newline='') as stream:
            sheet = [{k: (v or '').strip() for k, v in row.items()}
                     for row in csv.DictReader(stream)]
    for pair in replay_map(donor, samples, cells, counts, sheet, historical == 'true'):
        print(pair)

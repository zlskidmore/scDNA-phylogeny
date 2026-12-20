import io
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from consensus_or import parse_call_tsv
from build_sequoia_nr_nv_from_counts import build_rows


class CallIdentityTest(unittest.TestCase):
    def parse(self, text):
        with patch('builtins.open', return_value=io.StringIO(text)):
            return parse_call_tsv('calls.tsv', 'test')

    def test_requires_normalized_calls(self):
        for header in ['CHROM POS REF ALT A:DP', 'CHROM POS REF ALT CELL',
                       'CHROM POS REF ALT CELL PASS CELL']:
            with self.subTest(header=header), self.assertRaises(ValueError):
                self.parse(header.replace(' ', '\t') + '\n')

    def test_consensus_keeps_identity(self):
        header = 'CHROM\tPOS\tREF\tALT\tCELL\tPASS\n'
        key = 'chr1\t10\tA\tC\tlibrary_sc_01'
        self.assertEqual(self.parse(header + key + '\t1\n'), {tuple(key.split('\t'))})
        self.assertEqual(self.parse(header + key + '\t0\n'), set())
        for suffix in ('', '\tmaybe', '\t1\textra'):
            with self.assertRaises(ValueError):
                self.parse(header + key + suffix + '\n')

    def test_matrix_preserves_cell_id_unless_historical(self):
        with patch('build_sequoia_nr_nv_from_counts.read_counts', return_value={}):
            names = ['library_sc_01.counts']
            self.assertEqual(build_rows([], names)[0], ['library_sc_01'])
            self.assertEqual(build_rows([], names, historical=True)[0], ['sc_01'])

"""Synthetic regressions for exact cell IDs, caller replay and consensus output."""
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

BIN = Path(__file__).resolve().parents[1] / 'bin'
sys.path.insert(0, str(BIN))
from rebuild_merged_varpresence import read_matrix
from replay_identities import replay_map


class HardeningTest(unittest.TestCase):
    def test_replay_mapping(self):
        sheet = [dict(donor_id='demo', sample_id='libA', cell_id='cell_A'),
                 dict(donor_id='demo', sample_id='libB', cell_id='cell_B')]
        cells = ['cell_B', 'cell_A']
        self.assertEqual(replay_map('demo', ['libB', 'libA'], cells, cells, sheet),
                         ['libA:cell_A', 'libB:cell_B'])
        with self.assertRaisesRegex(ValueError, 'differ'):
            replay_map('demo', ['libB', 'libA'], cells, cells)
        with self.assertRaisesRegex(ValueError, 'differ'):
            replay_map('demo', ['libB', 'libA'], cells, ['cell_A'], sheet)
        with self.assertRaisesRegex(ValueError, 'one-to-one'):
            replay_map('demo', ['libB', 'libA'], cells, cells, sheet * 2)

    def test_replay_requires_exact_names(self):
        with self.assertRaisesRegex(ValueError, 'differ'):
            replay_map('100', ['100_sc_1'], ['100_sc_1'], ['prefix_100_sc_1'])

    def test_exact_header_without_sites(self):
        text = 'plateA_sc_1\tplateA_sc_2\tCHROM\tPOS\tREF\tALT\n'
        with patch('builtins.open', return_value=io.StringIO(text)):
            self.assertEqual(read_matrix('calls.tsv'), ([], ['plateA_sc_1', 'plateA_sc_2']))

    def test_duplicate_header(self):
        text = 'plateA_sc_1\tplateA_sc_1\tCHROM\tPOS\tREF\tALT\n1\t0\tchr1\t1\tA\tG\n'
        with patch('builtins.open', return_value=io.StringIO(text)):
            with self.assertRaisesRegex(SystemExit, 'colliding'):
                read_matrix('calls.tsv')

    def test_consensus_lf(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'in.tsv').write_text('CHROM\tPOS\tREF\tALT\tCELL\tPASS\nchr1\t1\tA\tC\tA\t1\n')
            subprocess.run([sys.executable, str(BIN / 'consensus_or.py'),
                            '--conbase', 'in.tsv', '--out-consensus', 'calls',
                            '--out-missed', 'missed', '--out-summary', 'summary'], cwd=tmp, check=True)
            for name in ['calls', 'missed', 'summary']:
                self.assertNotIn(b'\r', (root / name).read_bytes())

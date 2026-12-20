import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

BIN = Path(__file__).resolve().parents[1] / 'bin'


class BulkCountsTest(unittest.TestCase):
    def test_interval_and_zero_fill_conventions(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'sites.tsv').write_text(
                'CHROM\tPOS\tREF\tALT\nchr1\t5\tA\tG\nchr1\t9\tA\tT\n')
            (root / 'raw').mkdir()
            (root / 'raw/tumor.brc').write_text('chr1\t9\tA\t4\t=:0\tA:3\tT:1\n')
            observed = 'chr1\t9\t4\t3\t0\t1\t0\t0'
            missing = 'chr1\t5\t0\t0\t0\t0\t0\t0'
            for bulk in (True, False):
                subprocess.run([sys.executable, BIN / 'count_intervals.py', 'sites.tsv']
                               + (['--one-based'] if bulk else []), cwd=root, check=True)
                targets = root / ('targets.list' if bulk else 'targets.bed')
                self.assertEqual(targets.read_text().splitlines()[0],
                                 'chr1\t5\t5' if bulk else 'chr1\t4\t5')
                subprocess.run([sys.executable, BIN / 'sam_brc_to_table.py', 'positions.tsv', 'raw', 'counts']
                               + (['--bulk-order'] if bulk else []), cwd=root, check=True)
                rows = (root / 'counts/tumor.counts').read_text().splitlines()
                self.assertEqual(rows[1:], [observed, missing] if bulk else [missing, observed])

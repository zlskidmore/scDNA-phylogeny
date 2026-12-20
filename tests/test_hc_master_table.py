import csv
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from hc_master_table import build


class MasterTableTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.candidates, self.tumor, self.normal, self.out = [
            root / name for name in ('candidates', 'tumor', 'normal', 'master')]
        self.candidates.write_text('CHROM\tPOS\tREF\tALT\tncells\n'
                                   'chr1\t9\tA\tG\t3\nchr1\t10\tG\tT\t2\n')
        self.header = 'CHROM\tPOS\tcov\tA\tC\tT\tG\tN\n'
        self.zero = 'chr1\t9\t0\t0\t0\t0\t0\t0\n'
        self.tumor.write_text(self.header + self.zero + 'chr1\t10\t8\t0\t0\t2\t6\t0\n')
        self.normal.write_text(self.header + 'chr1\t10\t4\t0\t0\t0\t4\t0\n'
                               'chr1\t9\t5\t4\t0\t0\t1\t0\n')

    def test_coordinate_join_and_text_order(self):
        build(self.candidates, self.tumor, self.normal, self.out)
        with self.out.open() as stream:
            rows = list(csv.DictReader(stream, delimiter='\t'))
        self.assertEqual(len(rows[0]), 19)
        self.assertEqual([(r['POS'], r['ncells'], r['T-VAF'], r['N-VAF']) for r in rows],
                         [('10', '2', '0.25', '0'), ('9', '3', '-0.1', '0.2')])

    def test_missing_count(self):
        self.normal.write_text(self.header + self.zero)
        with self.assertRaisesRegex(ValueError, 'Missing normal counts'):
            build(self.candidates, self.tumor, self.normal, self.out)

    def test_duplicate_count(self):
        self.tumor.write_text(self.tumor.read_text() + self.zero)
        with self.assertRaisesRegex(ValueError, 'duplicate counts'):
            build(self.candidates, self.tumor, self.normal, self.out)

import csv
import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from hc_mt9 import HEADER, select


class MT9Test(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)
        self.master, self.bed, self.out = (root / x for x in ('master', 'bed', 'out'))
        self.bed.write_text('')

    def filter_rows(self, rows):
        with self.master.open('w') as stream:
            writer = csv.writer(stream, delimiter='\t')
            writer.writerow(HEADER)
            for pos, tumor, normal in rows:
                writer.writerow(['chr1', pos, 'A', 'C', 2] + tumor + normal)
        select(self.master, self.bed, self.out, 10, 10, .2, .2)
        with self.out.open() as stream:
            result = list(csv.reader(stream, delimiter='\t'))
        self.assertEqual(result[0][5], 'T.cov')
        return [int(r[1]) for r in result[1:]]

    def test_thresholds_and_four_bases(self):
        limit = [10, 8, 2, 0, 0, 0, .2]
        four = [10, 6, 2, 1, 1, 0, .2]
        high = [10, 7, 3, 0, 0, 0, .3]
        deep = [11, 11, 0, 0, 0, 0, 0]
        zero = [0] * 6 + [-.1]
        rows = [(1, limit, limit), (3, four, limit), (5, limit, four), (7, four, four)]
        for i, bad in enumerate((high, deep, zero)):
            rows.extend([(10+i*4, bad, limit), (12+i*4, limit, bad)])
        self.assertEqual(self.filter_rows(rows), [1, 3, 5])

    def test_bed_and_unsorted_predecessors(self):
        with gzip.open(self.bed, 'wt') as bed:
            bed.write('chr1\t6\t9\nchr1\t4\t7\n')
        good = [10, 10, 0, 0, 0, 0, 0]
        rows = [(p, good, good) for p in (10, 11, 20, 4, 7, 9)]
        self.assertEqual(self.filter_rows(rows), [20, 4])

import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from hc_candidate_sites import candidates


class CandidateSitesTest(unittest.TestCase):
    good = '0/1:3,3:6:30'
    low = '0|1:3,3:6:24'

    def calls(self, *cells):
        header = ['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT']
        row = ['chr1', '10', '.', 'A', 'G', '60', 'PASS', 'QD=6', 'GT:AD:DP:GQ']
        return list(candidates(['\t'.join(header + ['a', 'b', 'c']), '\t'.join(row + list(cells))]))

    def test_gq_qualifies_site_but_does_not_mask_support(self):
        self.assertEqual(self.calls(self.good, self.low, self.low), [])
        for third in (self.low, '0/1:3,3:6:.'):
            self.assertEqual(self.calls(self.good, self.good, third), [(('chr1', 10, 'A', 'G'), 3)])

    def test_masked_calls_do_not_contribute(self):
        for third in ('0/1:2,3:5:40', '0/1:4,2:6:40', '1/1:0,6:6:50', './.:.:.:.'):
            self.assertEqual(self.calls(self.good, self.good, third), [(('chr1', 10, 'A', 'G'), 2)])

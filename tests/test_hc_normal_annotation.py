import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'bin'))
from hc_normal_annotation import pileup_stats, read_mapq


class AnnotationTest(unittest.TestCase):
    def test_brc_zero_count_is_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'normal.brc'
            path.write_text('chr1\t10\tA\t3\tA:3:0:20\tC:0:0:0\n')
            self.assertEqual(read_mapq(path)['chr1', 10], {'A': 0.0, 'C': None})

    def test_pileup(self):
        def read(base, mq, paired):
            alignment = SimpleNamespace(query_sequence=base, mapping_quality=mq,
                                        is_proper_pair=paired)
            return SimpleNamespace(is_del=False, is_refskip=False, alignment=alignment,
                                   query_position=0)

        reads = [read('C', 50, True), read('C', 60, False), read('G', 10, True),
                 SimpleNamespace(is_del=True), SimpleNamespace(is_del=False, is_refskip=True)]
        bam = Mock()
        bam.pileup.return_value = [SimpleNamespace(pos=9, pileups=reads)]
        with patch.dict(sys.modules, numpy=SimpleNamespace(mean=lambda x: sum(x) / len(x))):
            stats = pileup_stats(bam, 'chr1', 10, 'A', 'C')
        self.assertEqual(stats, dict(ps_cov=3, ref_count=0, ref_mapq=None, ref_ppairs=None,
                                     alt_count=2, alt_mapq=55, alt_ppairs=0.5))

"""Synthetic Nextflow and LSF snapshots, no scheduler required."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


TOOL = Path(__file__).resolve().parents[1] / 'bin' / 'scdna-status'


class StatusTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.log = self.root / '.nextflow.log'
        self.trace = self.root / 'current.txt'
        self.trace.write_text('hash\tnative_id\tname\tstatus\n'
                              'aa/001\t10\tFULL:CALL (a)\tCOMPLETED\n'
                              'bb/002\t80\tFULL:CALL (b)\tCACHED\n')
        (self.root / 'trace-old.txt').write_text('unrelated\n')
        (self.root / 'full.json').write_text('{"donor_id":"DEMO"}')
        self.log.write_text(
            'Dec-20 12:00:00.000 [main] DEBUG nextflow.Session - Run name: test\n'
            'Workflow started -- trace file: current.txt\n'
            '[bb/002] Cached process > FULL:CALL (b)\n'
            '[cc/003] Cached process > FULL:CALL (c)\n' +
            ''.join('[LSF] submitted process FULL:STEP:{} (x) > jobId: {}; workDir: {}\n'
                    .format(name, jid, self.root) for name, jid in
                    [('CALL', 10), ('CALL', 11), ('START_SCAN2', 12)]))
        (self.root / '.command.log').write_text(
            '1 of 10 steps (10%) done\n6 of 10 steps (60%) done\n' + 'x' * 70000)

    def snapshot(self):
        return subprocess.check_output([sys.executable, str(TOOL)], cwd=str(self.root),
                                       env=dict(os.environ, PATH=str(self.root)),
                                       universal_newlines=True)

    def test_strict_preview_is_not_a_completed_analysis(self):
        self.log.write_text(
            'Dec-20 12:00:00.000 [main] DEBUG nextflow.cli.Launcher - $> nextflow run main.nf --entry FULL -preview\n'
            'INFO nextflow.cli.CmdRun - * PREVIEW * null [example]\n'
            'Execution complete -- Goodbye\n')
        out = self.snapshot()
        self.assertIn('PREVIEW', out.splitlines()[0])
        self.assertIn('SEQUOIA_TREE', out)

    def test_resume_and_scoped_batch(self):
        bjobs = self.root / 'bjobs'
        bjobs.write_text('#!/bin/sh\n[ "$*" = "-noheader -o jobid stat 11 12" ] || exit 1\n'
                         'echo "11 PEND"; echo "12 RUN"; echo "99 RUN"\n')
        bjobs.chmod(0o755)
        out = self.snapshot()
        self.assertIn('DEMO   test   ACTIVE', out)
        self.assertIn('SCAN2   6/10 steps (60.0%)', out)
        self.assertRegex(out, r'TOTAL\s+1\s+2\s+1\s+1\s+0\s+0\s+0')

    def register(self, *paths):
        with self.log.open('a') as stream:
            for path in paths:
                stream.write('Starting process > FULL:{}\n'.format(path))

    def test_checkpoint_and_downstream_visibility(self):
        # Precomputed GVCFs and SCAN2 objects bypass their producers.
        self.register('HC_SELECTION:JOINT_HC:HC_COMBINE', 'HC_SELECTION:SELECT_HC4K',
                      'HC_SELECTION:ANNOTATE_HC_NORMAL:ANNOTATE_MT9',
                      'SCAN2_CALLS:SCAN2_RESCUE', 'RECONSTRUCT:BUILD_DEPTHS',
                      'RECONSTRUCT:SEQUOIA_TREE')
        out = self.snapshot()
        self.assertIn('[SEQUOIA]', out)
        for name in ('SC_HAPLOTYPECALLER', 'SC_GATHER_GVCFS', 'START_SCAN2',
                     'EXTRACT_BULK_SITES', 'HISTORICAL_MERGE'):
            self.assertRegex(out, r'(?m)^' + name + r' .*SKIPPED$')
        for name in ('HC_COMBINE', 'ANNOTATE_MT9', 'SELECT_HC4K', 'SCAN2_RESCUE', 'BUILD_DEPTHS', 'SEQUOIA_TREE'):
            self.assertRegex(out, r'(?m)^' + name + r' .*WAITING$')

    def test_reused_processes_stay_separate(self):
        bulk = 'HC_SELECTION:COUNT_HC_BULK:COUNT_SITES:BAM_READCOUNT'
        self.register(bulk, 'HC_SELECTION:ANNOTATE_HC_NORMAL:BAM_READCOUNT',
                      'RECONSTRUCT:COUNT_SITES:BAM_READCOUNT',
                      'HC_SELECTION:CELL_GVCFS:SC_GATHER_GVCFS', 'RECONSTRUCT:SEQUOIA_TREE')
        with self.trace.open('a') as stream:
            stream.write('aa/456\t20\tFULL:{} (x)\tCOMPLETED\n'.format(bulk))
        out = self.snapshot()
        self.assertEqual([line.split()[-1] for line in out.splitlines()
                          if line.startswith('BAM_READCOUNT')], ['COMPLETE', 'WAITING', 'WAITING', 'SKIPPED'])
        self.assertRegex(out, r'(?m)^SC_GATHER_GVCFS .*WAITING$')

    def test_assignment_recounts_bulk_sites(self):
        self.register('RECONSTRUCT:SEQUOIA_TREE', 'RECONSTRUCT:VARIANT_ASSIGNMENT:BULK_CELL_PRESENCE',
                      'RECONSTRUCT:VARIANT_ASSIGNMENT:HISTORICAL_MERGE',
                      'RECONSTRUCT:VARIANT_ASSIGNMENT:ASSIGN_VARIANTS')
        out = self.snapshot().split('[VARIANT ASSIGNMENT]')[1]
        self.assertRegex(out, r'(?m)^BULK_CELL_PRESENCE .*WAITING$')
        self.assertRegex(out, r'(?m)^ASSIGN_VARIANTS .*WAITING$')

    def test_registration_in_progress(self):
        self.register('PREPARE_CALLER:CONBASE_PREPARE')
        out = self.snapshot()
        self.assertNotIn('SKIPPED', out)
        self.assertRegex(out, r'(?m)^SEQUOIA_TREE .*UNKNOWN$')

    def test_standalone_run_has_no_full_manifest(self):
        self.log.write_text('Dec-20 12:00:00.000 Workflow started -- trace file: current.txt\n')
        self.trace.write_text(self.trace.read_text().replace('FULL:', 'PARTIAL:'))
        self.assertNotIn('SEQUOIA_TREE', self.snapshot())

    def test_no_scheduler_partial_trace(self):
        with self.trace.open('a') as stream:
            stream.write('ab/123\t11\tCALL\tFAIL')
        out = self.snapshot()
        self.assertIn('bjobs unavailable', out)
        self.assertRegex(out, r'TOTAL\s+1\s+2\s+0\s+0\s+0\s+0\s+2')

    def test_failed_run(self):
        with self.trace.open('a') as stream:
            stream.write('ab/123\t11\tCALL\tFAILED\n')
        with self.log.open('a') as stream:
            stream.write('Session aborted\n - > Execution complete -- Goodbye\n')
        out = self.snapshot()
        self.assertIn('FAILED', out)
        self.assertNotIn('bjobs unavailable', out)
        self.assertRegex(out, r'TOTAL\s+1\s+2\s+0\s+0\s+0\s+1\s+1')

    def retry(self):
        with self.log.open('a') as stream:
            stream.write('[ab/123] NOTE: Process `FULL:STEP:CALL (x)` terminated with an error exit status (1) -- Execution is retried (1)\n')
        with self.trace.open('a') as stream:
            stream.write('ab/123\t11\tFULL:STEP:CALL (x)\tFAILED\n')

    def test_successful_retry(self):
        self.retry()
        with self.trace.open('a') as stream:
            stream.write('dd/321\t14\tFULL:STEP:CALL (x)\tCOMPLETED\n')
            stream.write('ee/432\t12\tFULL:START_SCAN2 (x)\tCOMPLETED\n')
        with self.log.open('a') as stream:
            stream.write(' - > Execution complete -- Goodbye\n')
        out = self.snapshot()
        self.assertIn('COMPLETED WITH RETRIES', out)
        self.assertNotIn('FAILED', out)
        self.assertRegex(out, r'TOTAL\s+3\s+2\s+0\s+0\s+1\s+0\s+0')

    def test_unrelated_success_cannot_hide_terminal_failure(self):
        self.retry()
        with self.trace.open('a') as stream:
            stream.write('de/222\t14\tFULL:STEP:CALL (x)\tFAILED\n')
            stream.write('ee/333\t15\tFULL:STEP:CALL (y)\tCOMPLETED\n')
        with self.log.open('a') as stream:
            stream.write('Execution cancelled -- Finishing pending tasks before exit\n')
        bjobs = self.root / 'bjobs'
        bjobs.write_text('#!/bin/sh\necho "12 RUN"\n')
        bjobs.chmod(0o755)
        out = self.snapshot()
        self.assertIn('FINISHING AFTER FAILURE', out)
        self.assertRegex(out, r'START_SCAN2 .*RUNNING')
        self.assertRegex(out, r'TOTAL\s+2\s+2\s+1\s+0\s+1\s+1\s+0')
        with self.log.open('a') as stream:
            stream.write(' - > Execution complete -- Goodbye\n')
        self.assertIn('DEMO   test   FAILED', self.snapshot())

    def test_missing_trace(self):
        self.trace.unlink()
        self.assertIn('Cannot read trace', self.snapshot())

    def test_success(self):
        with self.trace.open('a') as stream:
            stream.write('ab/123\t11\tCALL\tCOMPLETED\nab/456\t12\tSTART_SCAN2\tCOMPLETED\n')
        with self.log.open('a') as stream:
            stream.write(' - > Execution complete -- Goodbye\n')
        out = self.snapshot()
        self.assertIn('COMPLETED', out)
        self.assertRegex(out, r'TOTAL\s+3\s+2\s+0\s+0\s+0\s+0\s+0')


if __name__ == '__main__':
    unittest.main()

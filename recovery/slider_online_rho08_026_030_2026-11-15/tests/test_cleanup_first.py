import json
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch, Mock
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cleanup_first as c
import upgrade


class CleanupFirstTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='rho08-cleanup-')
        self.root = Path(self.tmp.name); self.project = self.root/'project'
        self.branch = self.project/'workflows/slider_online_015_025'
        self.branch.mkdir(parents=True)
        c.atomic(self.branch/'config.json', dict(source=str(self.project)))
        self.state = upgrade.state_dir(self.branch); self.state.mkdir(parents=True)
        self.archive = c.archive_for(self.branch); self.archive.mkdir(parents=True)
        self.plan = dict(project=str(self.project), progress=196, keep_all_directories=True,
                         protected_iterations='023 and later', summary=dict(files=2663744,logical_bytes=5*1024**3))
        c.atomic(self.archive/'PLAN.json',self.plan)
        self.certificate = dict(current_restart_verified=True,directories_removed=0,
                                protected_iterations='023 and later',summary=dict(files=2663744,removed=2663744))
        self.bundle = self.root/'bundle'; (self.bundle/'cleanup').mkdir(parents=True)
        (self.bundle/'cleanup/SHA256SUMS').write_text('')
        c.atomic(self.bundle/'launch.json',dict(gate='501',watchdog='502'))
        self.mb = types.SimpleNamespace(csvrows=lambda p:[dict(stage='196')],queue=lambda:[])

    def tearDown(self): self.tmp.cleanup()

    def test_scope_and_fingerprint(self):
        c.check_plan(self.branch,self.archive,self.state)
        self.plan['extra']='changed'
        c.atomic(self.archive/'PLAN.json',self.plan)
        with self.assertRaisesRegex(RuntimeError,'changed since'):
            c.check_plan(self.branch,self.archive,self.state)

    def test_expanded_scope_refused(self):
        self.plan['protected_iterations']='024 and later'
        c.atomic(self.archive/'PLAN.json',self.plan)
        with self.assertRaisesRegex(RuntimeError,'differs'):
            c.check_plan(self.branch,self.archive,self.state)

    def test_completed_cleanup_not_repeated(self):
        c.atomic(self.archive/'COMPLETE.json',self.certificate)
        with patch.object(c,'check_plan') as check:
            c.ensure(self.branch,self.mb,self.bundle); check.assert_not_called()

    def test_partial_certificate_refused(self):
        self.certificate['summary']['removed']-=1
        c.atomic(self.archive/'COMPLETE.json',self.certificate)
        with self.assertRaisesRegex(RuntimeError,'certificate'):
            c.ensure(self.branch,self.mb,self.bundle)

    def test_moved_checkpoint_refused(self):
        self.mb.csvrows=lambda p:[dict(stage='197')]
        with self.assertRaisesRegex(RuntimeError,'stage-196'):
            c.ensure(self.branch,self.mb,self.bundle)

    def run_engine(self, finish=True, rows=None, details=None):
        engine=types.SimpleNamespace()
        def main():
            self.assertIn('apply',sys.argv); self.assertNotIn('plan',sys.argv)
            engine.quiet_queue()
            if finish:c.atomic(self.archive/'COMPLETE.json',self.certificate)
        engine.main=Mock(side_effect=main)
        if rows is not None:self.mb.queue=lambda:rows
        spec=types.SimpleNamespace(loader=types.SimpleNamespace(exec_module=lambda module:None))
        before=sys.argv
        with patch.object(c.importlib.util,'spec_from_file_location',return_value=spec), \
             patch.object(c.importlib.util,'module_from_spec',return_value=engine), \
             patch.object(upgrade,'details',return_value=details), \
             patch.dict(os.environ,SLURM_JOB_ID='501',USER='test'):
            try:c.ensure(self.branch,self.mb,self.bundle)
            finally:self.assertIs(sys.argv,before)
        engine.main.assert_called_once()

    def test_existing_plan_apply_and_certificate_required(self):self.run_engine()

    def test_no_certificate_blocks_resume(self):
        with self.assertRaisesRegex(RuntimeError,'did not certify'):self.run_engine(finish=False)

    def test_unknown_job_blocks_cleanup(self):
        with self.assertRaisesRegex(RuntimeError,'other jobs stopped'):
            self.run_engine(rows=[dict(job='900',name='unrelated')])

    def test_exact_recovery_job_allowed(self):
        self.run_engine(rows=[dict(job='501'),dict(job='502')],details=dict(
            JobName='slide_rho08_recover',UserId='test(1)',WorkDir=str(self.bundle),
            Command=str(self.bundle/'recover_job'),JobState='PENDING',Dependency='afterany:501(unfulfilled)'))

    def test_wrong_recovery_identity_refused(self):
        with self.assertRaisesRegex(RuntimeError,'other jobs stopped'):
            self.run_engine(rows=[dict(job='502')],details=dict(JobName='unrelated'))


if __name__=='__main__':unittest.main()

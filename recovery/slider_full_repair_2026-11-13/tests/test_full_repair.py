import contextlib, importlib.util, json, os, shutil, subprocess, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import Mock, patch

SOURCE=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('full_repair',str(SOURCE/'full_repair.py'))
f=importlib.util.module_from_spec(spec);spec.loader.exec_module(f)

@contextlib.contextmanager
def no_lock(path):yield

class FullRepairTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='full-repair-test-');self.base=Path(self.temp.name)
        self.here=self.base/'bundle';self.here.mkdir()
        self.monitor=self.base/'monitor';self.root=self.base/'experiment';self.root.mkdir()
        self.clean=self.base/'cleanup';self.archive=self.base/'archive';self.archive.mkdir()
        self.repair_state=self.root/'repairs/quota_resume_2026-11-13';self.repair_state.mkdir(parents=True)
        self.patches=[patch.object(f,'HERE',self.here),patch.object(f,'MONITOR',self.monitor),
            patch.object(f,'ROOT',self.root),patch.object(f,'CLEAN',self.clean),
            patch.object(f,'ARCHIVE',self.archive),patch.object(f,'REPAIR_STATE',self.repair_state)]
        for p in self.patches:p.start()
        self.plan=dict(project=str(f.r.PROJECT),progress=196,keep_all_directories=True,
            protected_iterations='023 and later',summary=dict(files=f.EXPECTED_FILES,logical_bytes=5640000000))
        f.r.atomic(self.archive/'PLAN.json',self.plan)
    def tearDown(self):
        for p in reversed(self.patches):p.stop()
        self.temp.cleanup()
    def completion(self):
        f.r.atomic(self.archive/'COMPLETE.json',dict(current_restart_verified=True,directories_removed=0,
            protected_iterations='023 and later',summary=dict(files=f.EXPECTED_FILES,removed=f.EXPECTED_FILES)))
    def installed_cleanup(self):
        shutil.copytree(str(f.PAYLOAD/'cleanup_update'),str(self.clean))
    def certificates(self):
        f.r.atomic(self.repair_state/'INSTALLED.json',dict(changed_science=False))
        f.r.atomic(self.repair_state/'CONTINUED.json',dict(job='800'))
    def test_payload_install_reuses_identical_files_and_preserves_logs(self):
        f.install_payload();f.r.atomic(self.monitor/'repair_submission.json',dict(job='700'))
        original=f.r.sha(self.monitor/'recover.py');f.install_payload()
        self.assertEqual(f.r.sha(self.monitor/'recover.py'),original)
        self.assertEqual(f.r.read(self.monitor/'repair_submission.json')['job'],'700')
    def test_payload_difference_stops_before_writing_missing_files(self):
        self.monitor.mkdir();(self.monitor/'recover.py').write_text('different code')
        with self.assertRaises(RuntimeError):f.install_payload()
        self.assertFalse((self.monitor/'quota_report.py').exists())
    def test_plan_scope_and_fingerprint(self):
        f.check_plan()
        for key,value in [('protected_iterations','024 and later'),('keep_all_directories',False),('progress',197)]:
            x=dict(self.plan);x[key]=value;f.r.atomic(self.archive/'PLAN.json',x)
            with self.assertRaises(RuntimeError):f.check_plan()
        x=dict(self.plan);x['changed']='same scope but changed plan';f.r.atomic(self.archive/'PLAN.json',x)
        with self.assertRaisesRegex(RuntimeError,'changed since'):f.check_plan()
    def test_job_waits_for_success_and_checks_identity(self):
        with patch.object(f,'accounting',side_effect=[None,['700','slide_quota_repair','RUNNING','0:0'],
                ['700','slide_quota_repair','COMPLETED','0:0']]),patch.object(f.time,'sleep') as sleep:
            f.wait_job('700','slide_quota_repair');self.assertEqual(sleep.call_count,2)
        for result in [['700','other','COMPLETED','0:0'],['700','slide_quota_repair','FAILED','1:0']]:
            with patch.object(f,'accounting',return_value=result):
                with self.assertRaises(RuntimeError):f.wait_job('700','slide_quota_repair')
    def test_no_cleanup_before_repair_success(self):
        f.install_payload();f.r.atomic(self.monitor/'repair_submission.json',dict(job='700'))
        with patch.object(f.r,'lock',no_lock),patch.object(f.subprocess,'check_call'),\
             patch.object(f,'wait_job',side_effect=RuntimeError('repair failed')),patch.object(f,'submit_cleanup') as submit:
            with self.assertRaises(RuntimeError):f.coordinate('test')
            submit.assert_not_called()
        self.assertTrue((self.here/'ERROR.json').exists())
    def test_missing_continuation_certificate_blocks_cleanup(self):
        f.install_payload();f.r.atomic(self.monitor/'repair_submission.json',dict(job='700'))
        with patch.object(f.r,'lock',no_lock),patch.object(f.subprocess,'check_call'),\
             patch.object(f,'wait_job'),patch.object(f,'submit_cleanup') as submit:
            with self.assertRaisesRegex(RuntimeError,'without installation'):f.coordinate('test')
            submit.assert_not_called()
    def test_existing_repair_is_followed_without_resubmission(self):
        f.install_payload();f.r.atomic(self.monitor/'repair_submission.json',dict(job='700'));self.certificates()
        def wait(job,name):
            if job=='900':self.completion()
        with patch.object(f.r,'lock',no_lock),patch.object(f.subprocess,'check_call') as call,\
             patch.object(f,'wait_job',side_effect=wait),patch.object(f,'submit_cleanup',return_value='900'):
            f.coordinate('test')
        self.assertEqual(call.call_count,1);self.assertIn('quota_report.py',call.call_args[0][0][2])
        self.assertEqual(f.r.read(self.here/'DONE.json')['archived_files'],f.EXPECTED_FILES)
    def test_new_repair_launched_then_cleanup_waited_to_completion(self):
        f.install_payload();self.certificates();events=[]
        def command(args):
            events.append(Path(args[2]).name)
            if args[-1]=='retry':f.r.atomic(self.monitor/'repair_submission.json',dict(job='700'))
        def wait(job,name):
            events.append('wait '+job)
            if job=='900':self.completion()
        def submit():events.append('submit cleanup');return '900'
        with patch.object(f.r,'lock',no_lock),patch.object(f.subprocess,'check_call',side_effect=command),\
             patch.object(f,'wait_job',side_effect=wait),patch.object(f,'submit_cleanup',side_effect=submit):
            f.coordinate('test')
        self.assertEqual(events,['quota_report.py','recover.py','wait 700','submit cleanup','wait 900'])
    def test_submit_cleanup_once_with_positive_receipt(self):
        self.installed_cleanup()
        with patch.object(f.r,'queue',return_value=[]),patch.object(f.r,'output',return_value='900\n') as call:
            self.assertEqual(f.submit_cleanup(),'900');self.assertEqual(f.submit_cleanup(),'900')
            call.assert_called_once()
            self.assertEqual(call.call_args[0][0][-3:],[str(self.clean/'cleanup_job'),str(self.clean),'apply'])
        self.assertFalse((self.here/'cleanup_pending.json').exists())
    def test_ambiguous_submission_never_blindly_replayed(self):
        self.installed_cleanup()
        with patch.object(f.r,'queue',return_value=[]),\
             patch.object(f.r,'output',side_effect=subprocess.TimeoutExpired('sbatch',120)) as call:
            with self.assertRaises(subprocess.TimeoutExpired):f.submit_cleanup()
            with self.assertRaisesRegex(RuntimeError,'not acknowledged'):f.submit_cleanup()
            call.assert_called_once()
        self.assertTrue((self.here/'cleanup_pending.json').exists())
    def test_existing_exact_cleanup_is_adopted(self):
        self.installed_cleanup()
        row=dict(job='900',name='slider_archive_cleanup',workdir=str(self.clean),
                 command=' '.join([str(self.clean/'cleanup_job'),str(self.clean),'apply']))
        # Temporary paths have no spaces in the fixture; production paths do not either.
        with patch.object(f.r,'queue',return_value=[row]),patch.object(f.r,'output') as submit:
            self.assertEqual(f.submit_cleanup(),'900');submit.assert_not_called()
        self.assertTrue(f.r.read(self.here/'cleanup_submission.json')['adopted'])
    def test_unrelated_cleanup_not_adopted(self):
        self.installed_cleanup()
        row=dict(job='900',name='slider_archive_cleanup',workdir=str(self.clean),command='/other/job apply')
        with patch.object(f.r,'queue',return_value=[row]),patch.object(f.r,'output') as submit:
            with self.assertRaises(RuntimeError):f.submit_cleanup()
            submit.assert_not_called()
    def test_no_job_submitted_when_cleanup_already_certified(self):
        self.completion()
        with patch.object(f.r,'output') as submit:
            self.assertIsNone(f.submit_cleanup());submit.assert_not_called()
    def test_bad_cleanup_certificate_is_rejected(self):
        self.completion();x=f.r.read(self.archive/'COMPLETE.json');x['directories_removed']=1
        f.r.atomic(self.archive/'COMPLETE.json',x)
        with self.assertRaises(RuntimeError):f.cleanup_complete()
    def test_pending_marker_with_matching_acknowledgement_is_resolved(self):
        self.installed_cleanup();command=['sbatch','the-known-command']
        f.r.atomic(self.here/'cleanup_pending.json',dict(command=command))
        f.r.atomic(self.here/'cleanup_submission.json',dict(job='900',command=command))
        with patch.object(f.r,'output') as submit:
            self.assertEqual(f.submit_cleanup(),'900');submit.assert_not_called()
        self.assertFalse((self.here/'cleanup_pending.json').exists())
    def test_waits_for_slot_without_mutation_before_submission(self):
        self.installed_cleanup();rows=[dict(name='worker') for _ in range(300)]
        with patch.object(f.r,'queue',side_effect=[rows,[]]),patch.object(f.time,'sleep') as sleep,\
             patch.object(f.r,'output',return_value='900\n') as submit:
            self.assertEqual(f.submit_cleanup(),'900');submit.assert_called_once();sleep.assert_called_once_with(60)
    def test_running_coordinator_is_not_duplicated(self):
        with patch.dict(os.environ),patch.object(f.r,'lock',no_lock),patch.object(f,'active',return_value=True),\
             patch.object(f,'install_payload') as install,patch.object(f.subprocess,'Popen') as child:
            os.environ.pop('SLURM_JOB_ID',None);f.start()
            install.assert_not_called();child.assert_not_called()
    def test_detached_start_requires_new_process_acknowledgement(self):
        child=Mock(pid=42);child.poll.return_value=None
        def spawn(cmd,**kwargs):
            self.assertTrue(kwargs['start_new_session']);self.assertEqual(kwargs['stdin'],subprocess.DEVNULL)
            f.r.atomic(self.here/'coordinator.json',dict(token=cmd[-1],pid=42));return child
        with patch.dict(os.environ),patch.object(f.r,'lock',no_lock),patch.object(f,'active',side_effect=[False,True]),\
             patch.object(f.subprocess,'Popen',side_effect=spawn) as launch:
            os.environ.pop('SLURM_JOB_ID',None);f.start();launch.assert_called_once()
    def test_coordinator_child_exit_not_reported_as_started(self):
        child=Mock(pid=42);child.poll.return_value=1
        with patch.dict(os.environ),patch.object(f.r,'lock',no_lock),patch.object(f,'active',return_value=False),\
             patch.object(f.subprocess,'Popen',return_value=child):
            os.environ.pop('SLURM_JOB_ID',None)
            with self.assertRaisesRegex(RuntimeError,'did not acknowledge'):f.start()
    def test_complete_pipeline_uses_real_submission_receipt_flow(self):
        f.install_payload();self.installed_cleanup();events=[]
        def call(cmd):
            events.append(Path(cmd[2]).name)
            if cmd[-1]=='retry':
                f.r.atomic(self.monitor/'repair_submission.json',dict(job='700'));self.certificates()
        def acct(job):
            events.append('account '+job)
            if job=='900':self.completion()
            return [job,'slide_quota_repair' if job=='700' else 'slider_archive_cleanup','COMPLETED','0:0']
        def output(cmd):events.append('sbatch cleanup');self.assertEqual(cmd[-1],'apply');return '900\n'
        with patch.object(f.r,'lock',no_lock),patch.object(f.subprocess,'check_call',side_effect=call),\
             patch.object(f,'accounting',side_effect=acct),patch.object(f.r,'queue',return_value=[]),\
             patch.object(f.r,'output',side_effect=output):
            f.coordinate('test')
        self.assertEqual(events,['quota_report.py','recover.py','account 700','sbatch cleanup','account 900'])
        self.assertEqual(f.r.read(self.here/'cleanup_submission.json')['job'],'900')
        self.assertEqual(f.r.read(self.here/'DONE.json')['directories_removed'],0)

if __name__=='__main__':unittest.main(verbosity=2)

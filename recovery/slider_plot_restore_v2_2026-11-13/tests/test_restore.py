import contextlib, hashlib, importlib.util, json, os, shutil, subprocess, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import patch

SOURCE=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('plot_restore',str(SOURCE/'restore_and_resume.py'))
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
FULL_SOURCE=SOURCE.parent/'slider_full_repair_2026-11-13'
RUNTIME=SOURCE.parent/'slider_2tissue_parallel_2026-11-13/runtime'
with patch.object(m,'FULL',FULL_SOURCE):f=m.load_full()
r=f.r

class RestoreTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='plot-restore-test-');self.base=Path(self.temp.name)
        self.here=self.base/'helper';self.here.mkdir();self.state=self.here/'state';self.state.mkdir()
        self.root=self.base/'experiment';self.root.mkdir();self.code=self.root/'code';self.code.mkdir()
        self.full=self.base/'full';self.full.mkdir();self.monitor=self.base/'monitor';self.monitor.mkdir()
        self.repair=self.root/'repairs/quota_resume_2026-11-13';self.repair.mkdir(parents=True)
        self.archive=self.base/'archive';self.archive.mkdir()
        for name in ('plot_convergence.R','runtime_baseline_SHA256SUMS'):
            shutil.copyfile(str(SOURCE/name),str(self.here/name))
        self.baseline=r.manifest((self.here/'runtime_baseline_SHA256SUMS').read_bytes())
        for name in self.baseline:
            r.write(self.code/name,(RUNTIME/name).read_bytes())
        r.write(self.code/'SHA256SUMS',(self.here/'runtime_baseline_SHA256SUMS').read_bytes())
        self.edited=b'# My RStudio plotting changes\r\nplot(1:4)\r\n'
        r.write(self.code/m.PLOT,self.edited)
        for name in ('state.json','config.json','minibatch_config.json'):
            r.atomic(self.root/name,dict(preserved=name,checkpoint=196))
        r.atomic(self.root/'ERROR.json',dict(error='Three attempts exhausted; no gene skipped: CACYBP',job='50150329'))
        r.write(self.root/'prior_history.csv',b'prior history unchanged\n')
        r.write(self.root/'evaluation_history.csv',b'evaluation history unchanged\n')
        self.guards={p.name:p.read_bytes() for p in self.root.iterdir() if p.is_file()}
        self.patches=[patch.object(m,'HERE',self.here),patch.object(m,'STATE_HOME',self.here),patch.object(f,'HERE',self.full),
            patch.object(f,'ROOT',self.root),patch.object(f,'MONITOR',self.monitor),
            patch.object(f,'ARCHIVE',self.archive),patch.object(f,'REPAIR_STATE',self.repair)]
        for p in self.patches:p.start()
        r.atomic(self.monitor/'repair_submission.json',dict(job=m.FAILED_JOB,time=123))
        self.failed_receipt=(self.monitor/'repair_submission.json').read_bytes()
        r.write(self.monitor/('logs/repair_'+m.FAILED_JOB+'.err'),
            ('STOP: Installed file differs from reviewed versions: '+str(self.code/m.PLOT)+'\n').encode())
        r.atomic(self.full/'ERROR.json',dict(error='Job '+m.FAILED_JOB+' did not succeed: failed'))
        self.held=[];self.submissions=[];self.calls=[]
    def tearDown(self):
        for p in reversed(self.patches):p.stop()
        self.temp.cleanup()
    def assert_preserved(self):
        for name,data in self.guards.items():self.assertEqual((self.root/name).read_bytes(),data,name)
        for name,digest in self.baseline.items():
            if name!=m.PLOT:self.assertEqual(r.sha(self.code/name),digest,name)
    @contextlib.contextmanager
    def lock(self,path):
        path=Path(path)
        if path in self.held:raise RuntimeError('Already locked: '+str(path))
        self.held.append(path)
        try:yield
        finally:self.held.remove(path)
    def submit(self,cmd):
        self.assertNotIn(self.root/'.controller.lock',self.held)
        self.assertNotIn(self.repair/'repair.lock',self.held)
        self.assertIn(self.full/'coordinator.lock',self.held)
        self.assertEqual(cmd[-2:],[str(self.monitor/'repair_job'),str(self.monitor)])
        self.submissions.append(cmd);return '60001\n'
    def command(self,cmd):
        self.calls.append(cmd)
        if cmd[0]=='bash':self.assertEqual(self.held,[])
    @contextlib.contextmanager
    def mocked_rcc(self):
        with patch.dict(os.environ),patch.object(r,'lock',self.lock),\
             patch.object(f,'accounting',return_value=[m.FAILED_JOB,'slide_quota_repair','FAILED','1:0']),\
             patch.object(r,'queue',return_value=[]),patch.object(r,'check_quota',return_value={}),\
             patch.object(r,'output',side_effect=self.submit),patch.object(m.subprocess,'check_call',side_effect=self.command):
            os.environ.pop('SLURM_JOB_ID',None)
            yield
    def test_restore_preserves_edited_bytes_and_scientific_state(self):
        m.restore_plot(f,self.state)
        self.assertEqual((self.state/'original_plot_convergence.R').read_bytes(),self.edited)
        user=list((self.root/'analysis').glob('plot_convergence_user_*.R'))
        self.assertEqual(len(user),1);self.assertEqual(user[0].read_bytes(),self.edited)
        r.verify_tree(self.code,self.baseline);self.assert_preserved()
    def test_changed_nonplot_code_blocks_before_plot_changes(self):
        r.write(self.code/'fitter.R',b'changed scientific code')
        with self.assertRaisesRegex(RuntimeError,'fitter.R'):m.restore_plot(f,self.state)
        self.assertEqual((self.code/m.PLOT).read_bytes(),self.edited)
        self.assertFalse((self.state/'RESTORED.json').exists())
    def test_changed_plot_manifest_row_is_restored_and_backed_up(self):
        mapping=dict(self.baseline);mapping[m.PLOT]=r.sha(self.code/m.PLOT)
        original=r.sums(mapping);r.write(self.code/'SHA256SUMS',original)
        m.restore_plot(f,self.state)
        self.assertEqual((self.state/'original_code_SHA256SUMS').read_bytes(),original)
        self.assertEqual(r.manifest((self.code/'SHA256SUMS').read_bytes()),self.baseline)
    def test_other_manifest_change_blocks(self):
        mapping=dict(self.baseline);mapping['fitter.R']='0'*64;r.write(self.code/'SHA256SUMS',r.sums(mapping))
        with self.assertRaisesRegex(RuntimeError,'other changes'):m.restore_plot(f,self.state)
        self.assertEqual((self.code/m.PLOT).read_bytes(),self.edited)
    def test_missing_plot_can_be_restored(self):
        (self.code/m.PLOT).unlink();m.restore_plot(f,self.state)
        r.verify_tree(self.code,self.baseline)
        self.assertIsNone(r.read(self.state/'RESTORED.json')['original_sha256'])
        self.assert_preserved()
    def test_unsafe_analysis_path_blocks(self):
        r.write(self.root/'analysis',b'existing non-directory')
        with self.assertRaisesRegex(RuntimeError,'Analysis path'):m.restore_plot(f,self.state)
        self.assertEqual((self.code/m.PLOT).read_bytes(),self.edited)
    def test_interruption_after_plot_write_preserves_original_on_retry(self):
        original_write=r.write
        def interrupt(path,data):
            original_write(path,data)
            if Path(path)==self.code/m.PLOT:raise RuntimeError('simulated interruption')
        with patch.object(r,'write',side_effect=interrupt):
            with self.assertRaisesRegex(RuntimeError,'interruption'):m.restore_plot(f,self.state)
        m.restore_plot(f,self.state)
        self.assertEqual((self.state/'original_plot_convergence.R').read_bytes(),self.edited)
        self.assertEqual(list((self.root/'analysis').glob('*.R'))[0].read_bytes(),self.edited)
        self.assert_preserved()
    def test_replay_and_changed_checkpoint_detection(self):
        m.restore_plot(f,self.state);m.restore_plot(f,self.state)
        r.atomic(self.root/'state.json',dict(changed=True))
        with self.assertRaisesRegex(RuntimeError,'Checkpoint changed'):m.restore_plot(f,self.state)
    def test_existing_backup_cannot_be_replaced(self):
        r.write(self.state/'original_plot_convergence.R',b'different preserved version')
        with self.assertRaisesRegex(RuntimeError,'Existing backup differs'):m.restore_plot(f,self.state)
        self.assertEqual((self.code/m.PLOT).read_bytes(),self.edited)
    def test_advanced_repair_checkpoint_blocks_restoration(self):
        r.atomic(self.repair/'PLAN.json',dict(already_audited=True))
        with self.assertRaisesRegex(RuntimeError,'already progressed'):m.restore_plot(f,self.state)
    def test_complete_restore_and_acknowledged_resubmission_only_once(self):
        with self.mocked_rcc():m.apply(f);m.apply(f)
        self.assertEqual(len(self.submissions),1)
        self.assertEqual(r.read(self.monitor/'repair_submission.json')['job'],'60001')
        self.assertEqual((self.state/'failed_repair_submission.json').read_bytes(),self.failed_receipt)
        self.assertFalse((self.state/'submission_pending.json').exists())
        self.assertFalse((self.full/'ERROR.json').exists())
        self.assertTrue((self.state/'previous_full_repair_ERROR.json').exists())
        self.assert_preserved()
    def test_submission_timeout_never_resubmits_blindly(self):
        with self.mocked_rcc(),patch.object(r,'output',side_effect=subprocess.TimeoutExpired('sbatch',120)) as call:
            with self.assertRaises(subprocess.TimeoutExpired):m.apply(f)
            with self.assertRaisesRegex(RuntimeError,'Unacknowledged submission'):m.apply(f)
            call.assert_called_once()
        self.assertTrue((self.state/'submission_pending.json').exists())
        self.assertEqual(r.read(self.monitor/'repair_submission.json')['job'],m.FAILED_JOB)
        self.assert_preserved()
    def test_positive_ack_recovers_receipt_interruption_without_resubmit(self):
        with self.mocked_rcc(),patch.object(m,'publish_receipt',side_effect=RuntimeError('interrupted after ack')):
            with self.assertRaisesRegex(RuntimeError,'after ack'):m.apply(f)
        self.assertTrue((self.state/'SUBMITTED.json').exists())
        with self.mocked_rcc():m.apply(f)
        self.assertEqual(len(self.submissions),1)
        self.assertEqual(r.read(self.monitor/'repair_submission.json')['job'],'60001')
    def test_wrong_failed_job_state_blocks_before_restoration(self):
        with self.mocked_rcc(),patch.object(f,'accounting',return_value=[m.FAILED_JOB,'slide_quota_repair','RUNNING','0:0']):
            with self.assertRaisesRegex(RuntimeError,'not confirmed failed'):m.apply(f)
        self.assertEqual(self.submissions,[]);self.assertEqual((self.code/m.PLOT).read_bytes(),self.edited)
    def test_different_historical_log_does_not_override_direct_file_validation(self):
        data=b'Different historical log text\r\n'
        r.write(self.monitor/('logs/repair_'+m.FAILED_JOB+'.err'),data)
        with self.mocked_rcc():m.apply(f)
        self.assertEqual(len(self.submissions),1)
        self.assertFalse(r.read(self.state/'repair_log_review.json')['historical_literal_match'])
        self.assertEqual(list(self.state.glob('repair_50153294_*.err'))[0].read_bytes(),data)
        r.verify_tree(self.code,self.baseline);self.assert_preserved()
    def test_different_historical_log_cannot_authorize_changed_fitting_code(self):
        r.write(self.monitor/('logs/repair_'+m.FAILED_JOB+'.err'),b'Unrelated historical error\n')
        r.write(self.code/'fitter.R',b'changed scientific code')
        with self.mocked_rcc():
            with self.assertRaisesRegex(RuntimeError,'fitter.R'):m.apply(f)
        self.assertEqual(self.submissions,[]);self.assertEqual((self.code/m.PLOT).read_bytes(),self.edited)
    def test_missing_historical_log_still_checks_the_installed_files(self):
        (self.monitor/('logs/repair_'+m.FAILED_JOB+'.err')).unlink()
        with self.mocked_rcc():m.apply(f)
        self.assertFalse(r.read(self.state/'repair_log_review.json')['present'])
        r.verify_tree(self.code,self.baseline);self.assert_preserved()
    def test_log_bytes_are_preserved_without_whitespace_or_ansi_changes(self):
        data=b'\x1b[31mSTOP: Installed file differs from reviewed versions:\r\n  /project2/test/plot_convergence.R\x1b[0m\n'
        r.write(self.monitor/('logs/repair_'+m.FAILED_JOB+'.err'),data)
        m.preserve_repair_log(f,self.state)
        self.assertEqual(list(self.state.glob('repair_50153294_*.err'))[0].read_bytes(),data)
    def test_v2_uses_original_submission_state_from_separate_directory(self):
        replacement=self.base/'new-launcher';replacement.mkdir()
        for name in ('plot_convergence.R','runtime_baseline_SHA256SUMS'):
            shutil.copyfile(str(self.here/name),str(replacement/name))
        with patch.object(m,'HERE',replacement),self.mocked_rcc():m.apply(f);m.apply(f)
        self.assertEqual(len(self.submissions),1)
        self.assertTrue((self.state/'SUBMITTED.json').exists())
        self.assertFalse((replacement/'state').exists())
        self.assertEqual(r.read(self.monitor/'repair_submission.json')['job'],'60001')
    def test_active_science_jobs_block_before_restoration(self):
        with self.mocked_rcc(),patch.object(r,'queue',return_value=[dict(job='100',name=r.TWO_NAMES[0],state='RUNNING',reason='None')]):
            with self.assertRaisesRegex(RuntimeError,'still queued/running'):m.apply(f)
        self.assertEqual(self.submissions,[]);self.assertEqual((self.code/m.PLOT).read_bytes(),self.edited)
    def test_running_coordinator_blocks_before_restoration(self):
        self.held.append(self.full/'coordinator.lock')
        with self.mocked_rcc():
            with self.assertRaisesRegex(RuntimeError,'Already locked'):m.apply(f)
        self.assertEqual(self.submissions,[]);self.assertEqual((self.code/m.PLOT).read_bytes(),self.edited)
    def test_quota_check_failure_blocks_before_restoration(self):
        with self.mocked_rcc(),patch.object(r,'check_quota',side_effect=RuntimeError('stale quota')):
            with self.assertRaisesRegex(RuntimeError,'stale quota'):m.apply(f)
        self.assertEqual(self.submissions,[]);self.assertEqual((self.code/m.PLOT).read_bytes(),self.edited)
    def test_conflicting_repair_receipt_never_overwritten(self):
        command=['sbatch',str(self.monitor/'repair_job'),str(self.monitor)]
        r.atomic(self.state/'SUBMITTED.json',dict(job='60001',time=1,command=command))
        r.atomic(self.monitor/'repair_submission.json',dict(job='77777'))
        with self.mocked_rcc():
            with self.assertRaisesRegex(RuntimeError,'Another repair'):m.apply(f)
        self.assertEqual(r.read(self.monitor/'repair_submission.json')['job'],'77777')
    def test_supplied_plot_and_full_bundle_checksums(self):
        self.assertEqual(r.sha(SOURCE/m.PLOT),self.baseline[m.PLOT])
        with patch.object(m,'HERE',SOURCE),patch.object(m,'FULL',FULL_SOURCE):m.load_full()

if __name__=='__main__':unittest.main()

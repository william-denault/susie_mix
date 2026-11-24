import contextlib, importlib.util, os, shutil, subprocess, tempfile, unittest
from pathlib import Path
from unittest.mock import patch

SOURCE=Path(__file__).resolve().parents[1]
BASE=SOURCE.parent/'slider_full_repair_2026-11-13'
def module(name,path):
    spec=importlib.util.spec_from_file_location(name,str(path))
    obj=importlib.util.module_from_spec(spec);spec.loader.exec_module(obj);return obj
oldtests=module('original_tests',BASE/'tests/test_full_repair.py')
f=module('replacement',SOURCE/'replacement/full_repair.py')
f.PAYLOAD=oldtests.f.PAYLOAD
oldtests.f=f
installer=module('installer',SOURCE/'install_and_start.py')

class CoordinatorTests(oldtests.FullRepairTests):
    def setUp(self):
        super().setUp()
        self.queue_patch=patch.object(f.r,'queue',return_value=[]);self.queue_patch.start()
        self.ack_patch=patch.object(f,'PLOT_REPAIR_ACK',self.base/'ack.json');self.ack_patch.start()
    def tearDown(self):
        self.ack_patch.stop();self.queue_patch.stop();super().tearDown()
    def row(self,job='50156272',name='slide_quota_repair',state='PENDING'):
        folder=self.monitor if name=='slide_quota_repair' else self.clean
        cmd=[str(folder/('repair_job' if name=='slide_quota_repair' else 'cleanup_job')),str(folder)]
        if name!='slide_quota_repair':cmd.append('apply')
        return dict(job=job,name=name,state=state,reason='Priority',workdir=str(folder),command=' '.join(cmd))
    def test_live_pending_job_is_not_rejected_by_placeholder_accounting(self):
        with patch.object(f.r,'queue',side_effect=[[self.row()],[]]),\
             patch.object(f,'accounting',return_value=['50156272','slide_quota_repair','COMPLETED','0:0']) as acct,\
             patch.object(f.time,'sleep') as sleep:
            f.wait_job('50156272','slide_quota_repair')
        acct.assert_called_once();sleep.assert_called_once_with(60)
    def test_allocation_placeholders_wait_for_named_terminal_record(self):
        with patch.object(f,'accounting',side_effect=[['50156272','allocation','PENDING','0:0'],
                ['50156272','allocation','COMPLETED','0:0'],
                ['50156272','slide_quota_repair','COMPLETED','0:0']]),patch.object(f.time,'sleep') as sleep:
            f.wait_job('50156272','slide_quota_repair');self.assertEqual(sleep.call_count,2)
    def test_wrong_live_command_or_workdir_still_stops(self):
        for field,value in [('command','other_script'),('workdir','other_folder')]:
            row=self.row();row[field]=value
            with patch.object(f.r,'queue',return_value=[row]),patch.object(f,'accounting') as acct:
                with self.assertRaisesRegex(RuntimeError,'Unexpected live job identity'):f.wait_job('50156272','slide_quota_repair')
                acct.assert_not_called()
    def test_persistent_allocation_name_is_identified_by_verified_live_command(self):
        row=self.row();row['name']='allocation'
        with patch.object(f.r,'queue',side_effect=[[row],[]]),\
             patch.object(f,'accounting',return_value=['50156272','allocation','COMPLETED','0:0']),\
             patch.object(f.time,'sleep'):
            f.wait_job('50156272','slide_quota_repair')
        self.assertTrue((self.here/'job_identities/50156272.json').exists())
    def test_already_completed_allocation_is_identified_by_positive_submission_ack(self):
        cmd=['sbatch','--parsable','--chdir='+str(self.monitor),str(self.monitor/'repair_job'),str(self.monitor)]
        f.r.atomic(f.PLOT_REPAIR_ACK,dict(job='50156272',command=cmd))
        with patch.object(f,'accounting',return_value=['50156272','allocation','COMPLETED','0:0']),\
             patch.object(f.time,'sleep') as sleep:
            f.wait_job('50156272','slide_quota_repair');sleep.assert_not_called()
    def test_wrong_submission_command_does_not_certify_allocation(self):
        f.r.atomic(f.PLOT_REPAIR_ACK,dict(job='50156272',command=['sbatch','unrelated_job']))
        with patch.object(f,'accounting',return_value=['50156272','allocation','COMPLETED','0:0']),\
             patch.object(f.time,'monotonic',side_effect=[0,48*3600+1]):
            with self.assertRaisesRegex(RuntimeError,'Still waiting'):f.wait_job('50156272','slide_quota_repair')
    def test_verified_allocation_failure_still_blocks_cleanup(self):
        cmd=['sbatch','--chdir='+str(self.monitor),str(self.monitor/'repair_job'),str(self.monitor)]
        f.r.atomic(f.PLOT_REPAIR_ACK,dict(job='50156272',command=cmd))
        with patch.object(f,'accounting',return_value=['50156272','allocation','FAILED','1:0']):
            with self.assertRaisesRegex(RuntimeError,'did not succeed'):f.wait_job('50156272','slide_quota_repair')
    def test_live_job_finishing_is_not_certified_from_stale_accounting(self):
        with patch.object(f.r,'queue',side_effect=[[self.row(state='COMPLETING')],[]]),\
             patch.object(f,'accounting',return_value=['50156272','slide_quota_repair','COMPLETED','0:0']) as acct,\
             patch.object(f.time,'sleep'):
            f.wait_job('50156272','slide_quota_repair');acct.assert_called_once()
    def test_transient_queue_failure_keeps_waiting(self):
        with patch.object(f.r,'queue',side_effect=[subprocess.TimeoutExpired('squeue',120),[]]),\
             patch.object(f,'accounting',return_value=['50156272','slide_quota_repair','COMPLETED','0:0']),\
             patch.object(f.time,'sleep') as sleep:
            f.wait_job('50156272','slide_quota_repair');sleep.assert_called_once_with(60)
    def test_transient_accounting_failure_keeps_waiting(self):
        with patch.object(f,'accounting',side_effect=[subprocess.CalledProcessError(1,'sacct'),
                ['50156272','slide_quota_repair','COMPLETED','0:0']]),patch.object(f.time,'sleep') as sleep:
            f.wait_job('50156272','slide_quota_repair');sleep.assert_called_once_with(60)
    def test_unresolved_accounting_is_bounded_and_never_claims_success(self):
        with patch.object(f,'accounting',return_value=['50156272','allocation','COMPLETED','0:0']),\
             patch.object(f.time,'monotonic',side_effect=[0,48*3600+1]):
            with self.assertRaisesRegex(RuntimeError,'Still waiting'):f.wait_job('50156272','slide_quota_repair')
    def test_cleanup_uses_same_live_identity_handling(self):
        with patch.object(f.r,'queue',side_effect=[[self.row('900','slider_archive_cleanup')],[]]),\
             patch.object(f,'accounting',return_value=['900','slider_archive_cleanup','COMPLETED','0:0']),\
             patch.object(f.time,'sleep'):
            f.wait_job('900','slider_archive_cleanup')
    def test_old_coordinator_error_is_archived_without_touching_analysis_error(self):
        f.install_payload();f.r.atomic(self.monitor/'repair_submission.json',dict(job='50156272'));self.certificates()
        f.r.atomic(self.here/'ERROR.json',dict(error='Unexpected job identity: allocation'))
        old=(self.here/'ERROR.json').read_bytes()
        f.r.atomic(self.root/'ERROR.json',dict(error='analysis checkpoint unchanged'))
        analysis=(self.root/'ERROR.json').read_bytes()
        with patch.object(f.r,'lock',oldtests.no_lock),patch.object(f.subprocess,'check_call'),\
             patch.object(f,'wait_job'),patch.object(f,'submit_cleanup',return_value=None),\
             patch.object(f,'cleanup_complete',return_value=True):f.coordinate('new-token')
        self.assertFalse((self.here/'ERROR.json').exists())
        self.assertEqual(list((self.here/'previous_errors').glob('*.json'))[0].read_bytes(),old)
        self.assertEqual((self.root/'ERROR.json').read_bytes(),analysis)
    def test_existing_repair_to_cleanup_end_to_end_with_pending_placeholder(self):
        f.install_payload();self.installed_cleanup();self.certificates();events=[]
        f.r.atomic(self.monitor/'repair_submission.json',dict(job='50156272'))
        outputs=[['50156272','allocation','PENDING','0:0'],['50156272','slide_quota_repair','COMPLETED','0:0']]
        def acct(job):
            events.append('account '+job)
            if job=='900':self.completion();return [job,'slider_archive_cleanup','COMPLETED','0:0']
            return outputs.pop(0)
        def submit(cmd):events.append('submit cleanup');self.assertEqual(cmd[-1],'apply');return '900\n'
        with patch.object(f.r,'lock',oldtests.no_lock),patch.object(f.subprocess,'check_call') as command,\
             patch.object(f,'accounting',side_effect=acct),patch.object(f.r,'output',side_effect=submit),\
             patch.object(f.time,'sleep'):f.coordinate('test')
        self.assertEqual(events,['account 50156272','account 50156272','submit cleanup','account 900'])
        self.assertEqual(command.call_count,1);self.assertIn('quota_report.py',command.call_args[0][0][2])
        self.assertEqual(f.r.read(self.here/'DONE.json')['repair_job'],'50156272')

class InstallerTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='coordinator-fix-test-');self.base=Path(self.temp.name)
        self.target=self.base/'coordinator';shutil.copytree(str(BASE),str(self.target))
        self.monitor=self.base/'monitor';self.monitor.mkdir()
        f.r.atomic(self.monitor/'repair_submission.json',dict(job='50156272',replaces='50153294'))
        self.receipt=(self.monitor/'repair_submission.json').read_bytes()
        self.patches=[patch.object(installer,'TARGET',self.target),patch.object(f,'MONITOR',self.monitor),
            patch.object(installer,'load',return_value=f),patch.object(f.r,'lock',oldtests.no_lock)]
        for p in self.patches:p.start()
    def tearDown(self):
        for p in reversed(self.patches):p.stop()
        self.temp.cleanup()
    def test_updates_only_coordinator_and_manifest_and_preserves_existing_job(self):
        before={p.relative_to(self.target).as_posix():p.read_bytes() for p in self.target.rglob('*') if p.is_file()}
        with patch.dict(os.environ),patch.object(installer.subprocess,'check_call') as command,patch.object(f.r,'output') as submit:
            os.environ.pop('SLURM_JOB_ID',None);installer.main();installer.main();submit.assert_not_called()
        for name,data in before.items():
            if name not in ('full_repair.py','SHA256SUMS'):self.assertEqual((self.target/name).read_bytes(),data,name)
        self.assertEqual((self.monitor/'repair_submission.json').read_bytes(),self.receipt)
        self.assertEqual((self.target/'coordinator_fix_2026-11-13/original_full_repair.py').read_bytes(),before['full_repair.py'])
        self.assertEqual(command.call_count,2)
    def test_other_changed_bundle_file_prevents_installation(self):
        original=(self.target/'full_repair.py').read_bytes();(self.target/'status.sh').write_bytes(b'changed\n')
        with self.assertRaisesRegex(RuntimeError,'Unreviewed'):installer.main()
        self.assertEqual((self.target/'full_repair.py').read_bytes(),original)
    def test_different_repair_receipt_blocks_without_submission(self):
        f.r.atomic(self.monitor/'repair_submission.json',dict(job='60000000'))
        original=(self.target/'full_repair.py').read_bytes()
        with patch.object(installer.subprocess,'check_call') as command:
            with self.assertRaisesRegex(RuntimeError,'existing repair'):installer.main()
            command.assert_not_called()
        self.assertEqual((self.target/'full_repair.py').read_bytes(),original)
    def test_interrupted_install_between_script_and_manifest_is_replayable(self):
        original=f.r.write
        def interrupt(path,data):
            original(path,data)
            if Path(path)==self.target/'full_repair.py':raise RuntimeError('simulated interruption')
        with patch.object(f.r,'write',side_effect=interrupt):
            with self.assertRaisesRegex(RuntimeError,'interruption'):installer.main()
        with patch.object(installer.subprocess,'check_call'):installer.main()
        installer.verify()

if __name__=='__main__':unittest.main(verbosity=2)

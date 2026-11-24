import contextlib, importlib.util, json, os, subprocess, sys, tempfile, time, unittest
from pathlib import Path
from unittest.mock import Mock, patch

HERE=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('quota_report_test',str(HERE/'quota_report.py'))
qr=importlib.util.module_from_spec(spec);spec.loader.exec_module(qr)
REPORT='''home blocks (user) 20G 30G 35G none
files (user) 200000 300000 1000000 none
>>> Capacity Filesystem: project (GPFS)
mstephens blocks (group) 1T 10T 11T none
files (group) 100 500 600 none
>>> Capacity Filesystem: project2 (GPFS)
mstephens blocks (group) 20.65T 43.49T 44.49T none
files (group) 7119977 7329800 8062780 none
dfreedman blocks (group) 200G 500G 550G none
files (group) 6776 575000 632500 none
'''

@contextlib.contextmanager
def no_lock(path):yield

class ReportTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='quota-report-test-');self.directory=Path(self.tmp.name)
        self.root=self.directory/'experiment';self.root.mkdir()
        self.patches=[patch.object(qr,'REPORT_DIR',self.directory),patch.object(qr,'ROOT',self.root),patch.dict(os.environ)]
        for p in self.patches:p.start()
        os.environ.pop('SLURM_JOB_ID',None)
    def tearDown(self):
        for p in reversed(self.patches):p.stop()
        self.tmp.cleanup()
    def publish(self):
        with patch.object(qr.subprocess,'run',return_value=subprocess.CompletedProcess([],0,REPORT,'')) as cmd:
            x=qr.refresh_once()
            cmd.assert_called_once_with([qr.QUOTA_COMMAND,'--verbose=yes'],stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,universal_newlines=True,timeout=60)
        return x
    def test_selects_only_project2_group(self):
        self.assertEqual(qr.numbers(REPORT),(7119977,7329800,8062780))
    def test_ambiguous_missing_or_malformed_report_is_rejected(self):
        for text in ['',REPORT.replace('project2','project3'),REPORT+REPORT,
                     REPORT.replace('7119977 7329800 8062780','7119977 unlimited 8062780'),
                     REPORT.replace('7329800 8062780','9000000 8062780')]:
            with self.assertRaises(RuntimeError):qr.numbers(text)
    def test_refresh_and_read_roundtrip(self):
        x=self.publish();self.assertTrue(x['ok']);self.assertEqual(qr.read_current()['used'],7119977)
        self.assertFalse(any(self.directory.glob('*.tmp.*')))
    def test_empty_success_replaces_previous_good_report(self):
        self.publish()
        with patch.object(qr.subprocess,'run',return_value=subprocess.CompletedProcess([],0,'','')):
            x=qr.refresh_once()
        self.assertFalse(x['ok']);self.assertIn('empty report',x['error'])
        with self.assertRaisesRegex(RuntimeError,'quota query failed'):qr.read_current()
    def test_silent_gateway_failure_exposed_by_verbose_output(self):
        with patch.object(qr.subprocess,'run',return_value=subprocess.CompletedProcess([],0,'Error: gateway denied','')):
            x=qr.refresh_once()
        self.assertFalse(x['ok']);self.assertIn('gateway denied',x['error'])
    def test_nonzero_exit_never_uses_apparently_valid_stdout(self):
        self.publish()
        with patch.object(qr.subprocess,'run',return_value=subprocess.CompletedProcess([],127,REPORT,'missing program')):
            x=qr.refresh_once()
        self.assertFalse(x['ok']);self.assertIn('missing program',x['error'])
        with self.assertRaises(RuntimeError):qr.read_current()
    def test_timeout_invalidates_previous_success(self):
        self.publish()
        with patch.object(qr.subprocess,'run',side_effect=subprocess.TimeoutExpired('quota',60,stderr=b'timed out')):
            x=qr.refresh_once()
        self.assertFalse(x['ok']);self.assertIn('timed out',x['error'])
        with self.assertRaises(RuntimeError):qr.read_current()
    def test_compute_jobs_cannot_poll_or_start_reporter(self):
        with patch.dict(os.environ,{'SLURM_JOB_ID':'999'}),patch.object(qr.subprocess,'run') as cmd:
            with self.assertRaises(RuntimeError):qr.refresh_once()
            with self.assertRaises(RuntimeError):qr.start()
            cmd.assert_not_called()
    def test_compute_reader_makes_no_command_calls(self):
        self.publish()
        with patch.dict(os.environ,{'SLURM_JOB_ID':'999'}),patch.object(qr.subprocess,'run') as cmd:
            self.assertEqual(qr.read_current()['hard'],8062780);cmd.assert_not_called()
    def test_expiry_and_future_timestamp(self):
        x=self.publish()
        self.assertEqual(qr.read_current(now=x['checked']+899)['used'],7119977)
        for now in (x['checked']+900,x['checked']-30):
            with self.assertRaisesRegex(RuntimeError,'stale or dated'):qr.read_current(now=now)
    def test_corrupt_report_identity_and_counts(self):
        original=self.publish()
        for key,value in [('group','other'),('filesystem','project'),('checked',True),('report',None),
                          ('report_sha256','changed'),('used',1),('ok',False),('schema',2)]:
            record=dict(original);record[key]=value;qr.atomic(self.directory/'live_quota.json',record)
            with self.assertRaises(RuntimeError):qr.read_current()
        qr.atomic(self.directory/'live_quota.json',[])
        with self.assertRaises(RuntimeError):qr.read_current()
    def test_missing_or_truncated_report(self):
        with self.assertRaises(RuntimeError):qr.read_current()
        (self.directory/'live_quota.json').write_text('{')
        with self.assertRaises(RuntimeError):qr.read_current()
    def test_start_existing_monitor_does_not_duplicate_it(self):
        self.publish()
        with patch.object(qr,'lock',no_lock),patch.object(qr,'monitor_active',return_value=True),\
             patch.object(qr.subprocess,'Popen') as child:
            qr.start();child.assert_not_called()
    def test_start_detaches_and_requires_its_own_acknowledgement(self):
        child=Mock(pid=42);child.poll.return_value=None
        def spawn(cmd,**kwargs):
            self.assertTrue(kwargs['start_new_session']);self.assertTrue(kwargs['close_fds'])
            self.assertEqual(kwargs['stdin'],subprocess.DEVNULL)
            qr.atomic(self.directory/'monitor.json',dict(token=cmd[-1],pid=42))
            return child
        with patch.object(qr,'lock',no_lock),patch.object(qr,'monitor_active',side_effect=[False,True]),\
             patch.object(qr.subprocess,'run',return_value=subprocess.CompletedProcess([],0,REPORT,'')),\
             patch.object(qr.subprocess,'Popen',side_effect=spawn) as popen:
            qr.start();popen.assert_called_once()
        qr.read_current()
    def test_failed_first_report_does_not_start_process(self):
        with patch.object(qr,'lock',no_lock),patch.object(qr,'monitor_active',return_value=False),\
             patch.object(qr.subprocess,'run',return_value=subprocess.CompletedProcess([],0,'','')),\
             patch.object(qr.subprocess,'Popen') as child:
            with self.assertRaises(RuntimeError):qr.start()
            child.assert_not_called()
    def test_child_exit_is_not_reported_as_success(self):
        child=Mock(pid=42);child.poll.return_value=1
        qr.atomic(self.directory/'monitor.json',dict(token='an-old-launch',pid=99))
        with patch.object(qr,'lock',no_lock),patch.object(qr,'monitor_active',return_value=False),\
             patch.object(qr.subprocess,'run',return_value=subprocess.CompletedProcess([],0,REPORT,'')),\
             patch.object(qr.subprocess,'Popen',return_value=child):
            with self.assertRaisesRegex(RuntimeError,'did not acknowledge'):qr.start()
    def test_monitor_stops_after_completion_without_changing_workflow(self):
        def sleep(seconds):
            self.assertEqual(seconds,300);(self.root/'COMPLETE.json').write_text('{}')
        with patch.object(qr,'lock',no_lock),patch.object(qr.time,'sleep',side_effect=sleep),\
             patch.object(qr.subprocess,'run',return_value=subprocess.CompletedProcess([],0,REPORT,'')) as cmd:
            qr.monitor('token');cmd.assert_called_once()
        self.assertEqual(json.loads((self.directory/'monitor.json').read_text())['token'],'token')
        self.assertEqual([p.name for p in self.root.iterdir()],['COMPLETE.json'])

if __name__=='__main__':unittest.main(verbosity=2)

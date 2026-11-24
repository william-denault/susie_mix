import contextlib
import csv
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

BUNDLE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BUNDLE))
import runtime as r


@contextlib.contextmanager
def unlocked(path):yield


class RuntimeTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='likelihood-export-')
        self.source=Path(self.temp.name).resolve()/'initialization_attempt';self.source.mkdir()
        self.root=self.source/'likelihoods_2026-11-18'
        self.original={'config.json':'{"identity": "original"}', 'active_scan.txt':'keep running',
                       'summary/lead_snps_all.rds':'original main', 'summary/lead_snps_all.csv.gz':'original CSV',
                       'summary/lead_snps_details.rds':'original detail','CONFIG_SHA256':'frozen',
                       'inputs/READY.rds':'ready','inputs/genes.csv':'index,gene\n1,GENE\n'}
        for name,value in self.original.items():
            p=self.source/name;p.parent.mkdir(exist_ok=True,parents=True);p.write_text(value)
        self.rows=[];self.calls=[];self.serial=100;self.states='';self.fail_dry=False;self.ambiguous=False
        self.patches=[patch.object(r,'SOURCE',self.source),patch.object(r,'DEFAULT_ROOT',self.root),
          patch.object(r,'source_config',return_value={'created_utc':'2026-11-17T00:00:00'}),
          patch.object(r.base,'lock',side_effect=unlocked),patch.object(r.base,'queue',side_effect=lambda:list(self.rows)),
          patch.object(r.base,'command',side_effect=self.command),patch.dict(os.environ,{'USER':'fixture_user'})]
        for p in self.patches:p.start()

    def tearDown(self):
        for name,value in self.original.items():self.assertEqual((self.source/name).read_text(),value)
        for p in reversed(self.patches):p.stop()
        self.temp.cleanup()

    def command(self,args):
        self.calls.append(args);self.assertIn(args[0],('sacct','sbatch'))
        if args[0]=='sacct':return SimpleNamespace(returncode=0,stdout=self.states,stderr='')
        self.assertIn('--account=pi-dfreedman',args);self.assertIn('--partition=caslake',args)
        self.assertIn('--mem=16G',args);self.assertFalse(any(x.startswith('--array=') for x in args))
        if '--test-only' in args:return SimpleNamespace(returncode=int(self.fail_dry),stdout='',stderr='dry run rejected')
        self.serial+=1;jid=str(self.serial)
        name=next(x.split('=',1)[1] for x in args if x.startswith('--job-name='))
        self.rows.append(dict(job=jid,array=jid,name=name,state='PENDING',reason='Priority'))
        if self.ambiguous:raise subprocess.TimeoutExpired(args,120)
        return SimpleNamespace(returncode=0,stdout=jid+'\n',stderr='')

    def start(self):
        with contextlib.redirect_stdout(io.StringIO()):r.start(self.root)
        return r.config(self.root)

    def finished(self):
        r.base.atomic(self.source/'SUMMARY_DONE.json',dict(status='COMPLETE_WITH_FAILURES',summary=str(self.source/'summary/lead_snps_all.csv.gz')))

    def fake_export(self,args):
        dest=Path(args[4]);dest.mkdir(exist_ok=True)
        for name in ('lead_snps_all.rds','lead_snps_all.csv.gz'):shutil.copyfile(str(self.source/'summary'/name),str(dest/name))
        (dest/'matrix.rds').write_bytes(b'likelihoods')
        (dest/'export_counts.tsv').write_text('genes\ttissues\tmatrix_rows\tunavailable_rows\tassociation_filter\n1\t1\t2\t0\tnone\n')

    def test_launch_repeat_and_original_untouched(self):
        self.start();before=len(self.calls);self.start();self.assertEqual(len(self.calls),before)
        self.assertEqual(len(r.base.jobs(self.root)),1)

    def test_nonempty_unknown_directory_rejected(self):
        self.root.mkdir();(self.root/'precious').write_text('keep')
        with self.assertRaises(RuntimeError):self.start()
        self.assertFalse(self.calls)

    def test_dry_run_rejection_submits_nothing(self):
        self.fail_dry=True
        with self.assertRaises(RuntimeError):self.start()
        self.assertEqual(len(self.rows),0)
        self.assertFalse(list((self.root/'jobs').glob('*.intent.json')))

    def test_full_user_budget_waits(self):
        self.rows=[dict(job=str(i),name='other',state='PENDING',reason='JobHeldUser') for i in range(1000)]
        self.start();self.assertFalse(self.calls)
        self.rows=[];self.start();self.assertEqual(len(r.base.jobs(self.root)),1)

    def test_ambiguous_ack_recovered_without_resubmission(self):
        self.ambiguous=True
        with self.assertRaises(subprocess.TimeoutExpired):self.start()
        submitted=len(self.calls);self.ambiguous=False;self.start()
        self.assertEqual(len(self.calls),submitted)
        self.assertFalse(list((self.root/'jobs').glob('*.intent.json')))

    def test_ambiguous_ack_missing_queue_does_not_replay(self):
        self.ambiguous=True
        with self.assertRaises(subprocess.TimeoutExpired):self.start()
        self.rows=[];self.ambiguous=False
        with self.assertRaises(RuntimeError):self.start()
        self.assertEqual(sum(c[0]=='sbatch' and '--test-only' not in c for c in self.calls),1)

    def test_absent_job_waits_for_terminal_accounting(self):
        self.start();self.rows=[];self.start();self.assertEqual(len(r.base.jobs(self.root)),1)
        jid=r.base.jobs(self.root)[0]['job'];self.states=jid+'|FAILED|1:0\n';self.start()
        self.assertEqual(len(r.base.jobs(self.root)),2)

    def test_waiting_does_not_call_R(self):
        cfg=self.start()
        with patch.object(r.subprocess,'check_call') as call:self.assertFalse(r.tick(self.root,cfg));call.assert_not_called()
        self.assertEqual(r.base.read(self.root/'heartbeat.json')['state'],'WAITING_FOR_SCAN')

    def test_source_error_stops_wait(self):
        cfg=self.start();r.base.atomic(self.source/'ERROR.json',dict(error='scan error'))
        with self.assertRaises(RuntimeError):r.tick(self.root,cfg)

    def test_atomic_export_and_idempotence(self):
        cfg=self.start();self.finished()
        with patch.object(r.subprocess,'check_call',side_effect=self.fake_export) as call:
            self.assertTrue(r.tick(self.root,cfg));call.assert_called_once()
            r.export(self.root,cfg);call.assert_called_once()
        self.assertEqual(r.base.read(self.root/'DONE.json')['source_status'],'COMPLETE_WITH_FAILURES')
        self.assertTrue((self.root/'results/SHA256SUMS').exists())

    def test_R_failure_never_publishes_results(self):
        cfg=self.start();self.finished()
        with patch.object(r.subprocess,'check_call',side_effect=RuntimeError('bad weights')):
            with self.assertRaises(RuntimeError):r.tick(self.root,cfg)
        self.assertFalse((self.root/'results').exists());self.assertFalse((self.root/'DONE.json').exists())

    def test_source_changed_during_export_never_publishes(self):
        cfg=self.start();self.finished()
        def changed(args):
            self.fake_export(args)
            r.base.atomic(self.source/'SUMMARY_DONE.json',dict(status='COMPLETE',summary=str(self.source/'summary/lead_snps_all.csv.gz')))
        with patch.object(r.subprocess,'check_call',side_effect=changed):
            with self.assertRaises(RuntimeError):r.export(self.root,cfg)
        self.assertFalse((self.root/'results').exists())

    def test_recover_post_publication_interruption(self):
        cfg=self.start();self.finished()
        with patch.object(r.subprocess,'check_call',side_effect=self.fake_export),patch.object(r,'publish_done',side_effect=RuntimeError('interrupted')):
            with self.assertRaises(RuntimeError):r.export(self.root,cfg)
        self.assertTrue((self.root/'results').exists());self.assertFalse((self.root/'DONE.json').exists())
        with patch.object(r.subprocess,'check_call') as call:r.export(self.root,cfg);call.assert_not_called()
        self.assertTrue((self.root/'DONE.json').exists())

    def test_modified_output_rejected(self):
        cfg=self.start();self.finished()
        with patch.object(r.subprocess,'check_call',side_effect=self.fake_export):r.export(self.root,cfg)
        (self.root/'results/matrix.rds').write_bytes(b'changed')
        with self.assertRaises(RuntimeError):r.export(self.root,cfg)

    def test_rotation_dependency_and_no_gene_submission(self):
        self.start();job=r.base.jobs(self.root)[0]
        with patch.dict(os.environ,{'SLURM_JOB_ID':job['job'],'SLURM_JOB_ACCOUNT':'pi-dfreedman','SLURM_JOB_PARTITION':'caslake'}),\
             patch.object(r,'tick',return_value=False),patch.object(r.time,'monotonic',side_effect=[0,18001]):
            r.run_job(self.root,job['key'])
        self.assertEqual(len(r.base.jobs(self.root)),2)
        self.assertIn('--dependency=afterany:'+job['job'],self.calls[-1])

    def test_resume_archives_error_and_reuses_active_job(self):
        self.start();r.base.atomic(self.root/'ERROR.json',dict(error='previous'))
        with self.assertRaises(RuntimeError):self.start()
        before=len(self.calls)
        with contextlib.redirect_stdout(io.StringIO()):r.start(self.root,resume=True)
        self.assertEqual(len(self.calls),before);self.assertFalse((self.root/'ERROR.json').exists())

    def test_wrong_model_fails_before_launch(self):
        with patch.object(r,'source_config',side_effect=RuntimeError('model differs')):
            with self.assertRaises(RuntimeError):self.start()
        self.assertFalse(self.root.exists());self.assertFalse(self.calls)

    def test_queue_error_never_assumes_empty_queue(self):
        with patch.object(r.base,'queue',side_effect=RuntimeError('squeue unavailable')):
            with self.assertRaises(RuntimeError):self.start()
        self.assertFalse(self.calls)

    def test_wrong_account_job_rejected(self):
        self.start();job=r.base.jobs(self.root)[0]
        with patch.dict(os.environ,{'SLURM_JOB_ID':job['job'],'SLURM_JOB_ACCOUNT':'pi-mstephens','SLURM_JOB_PARTITION':'caslake'}):
            with self.assertRaises(RuntimeError):r.run_job(self.root,job['key'])

    def test_changed_extension_config_rejected(self):
        self.start();cfg=r.base.read(self.root/'config.json');cfg['source']='other'
        r.base.atomic(self.root/'config.json',cfg)
        with self.assertRaises(RuntimeError):self.start()


if __name__=='__main__':unittest.main(verbosity=2)

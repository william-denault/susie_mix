"""Synthetic filesystem tests only; never reads/deletes production results."""
import contextlib
import csv
import importlib.util
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location('cleanup', str(HERE.parent / 'cleanup.py'))
c = importlib.util.module_from_spec(spec); spec.loader.exec_module(c)


def put(p, content=b'fixture\n'):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_bytes(content)


class CleanupTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='slider-cleanup-test-')
        self.base = Path(self.tmp.name).resolve()
        self.project = self.base / 'project'; self.project.mkdir()
        self.archive = self.base / 'archive'; self.archive.mkdir()
        self.branch = self.project / c.WORKFLOW; self.branch.mkdir(parents=True)
        self.root = self.project / 'results_slide_prior_em'
        self.stages = {}
        for stage, iteration in enumerate([15, 22, 23, 24, 25], 1):
            self.stages[stage] = dict(stage=str(stage), iteration=str(iteration), batch='1',
                directory='../../results_slide_prior_em/iteration_%03d/batches/batch_01' % iteration)
        c.TASK_CACHE.clear()
        self.db = c.database(self.archive)

    def tearDown(self):
        self.db.close()
        self.tmp.cleanup()

    def select(self, relative, data=b'fixture\n'):
        p = self.project / relative; put(p, data)
        choice = c.classification(self.project, relative, self.stages, 4)
        self.assertIsNotNone(choice, relative)
        s = p.stat()
        self.db.execute('INSERT INTO files(path,unit,category,size,mtime,dev,ino) VALUES(?,?,?,?,?,?,?)',
                        (relative, choice[0], choice[1], s.st_size, s.st_mtime_ns, str(s.st_dev), str(s.st_ino)))
        self.db.commit()
        return choice[0], p

    def pack(self, unit):
        c.archive_unit(self.project, self.archive, self.db, unit, lambda: None)
        c.verify_archive(self.archive, self.db, unit)

    def task(self, number, stage, job='1234'):
        td = self.branch / 'tasks' / ('task_%06d' % number)
        task = dict(stage=stage, genes=['T','F','TBXT'], directory=str(td),
                    stage_dir=str((self.branch / self.stages[stage]['directory']).resolve()))
        td.mkdir(parents=True, exist_ok=True)
        c.atomic(td / 'task.json', task)
        c.atomic(td / 'submission.json', dict(job=job, task=task))
        return td

    def test_scope_and_protected_results(self):
        for i in range(23):
            rel = 'results_slide_prior_em/iteration_%03d/results/T.rds' % i
            self.assertEqual(c.classification(self.project,rel,self.stages,4)[1], 'old_fits')
        for i in [23,24,25,26,999]:
            for sub in ['results/T.rds','logs/worker.err','batches/batch_01/receipts/T.json']:
                self.assertIsNone(c.classification(self.project,'results_slide_prior_em/iteration_%03d/%s' % (i,sub),self.stages,4))
        for prefix in ['results','results_em','results_slide','simulation results','script','job']:
            self.assertIsNone(c.classification(self.project,prefix+'/iteration_000/log.out',self.stages,4))
        for sub in ['prior_history.csv','pooled_counts.csv','settings.rds','recovery/parallel/index.rds',
                    'batches/batch_01/history.csv','batches/batch_01/input.rds',
                    'batches/batch_01/commit.rds','batches/batch_01/counts.csv','unknown/T.rds']:
            self.assertIsNone(c.classification(self.project,'results_slide_prior_em/iteration_015/'+sub,self.stages,4))

    def test_task_logs_require_matching_registration(self):
        old=self.task(1,1); new=self.task(2,3)
        self.assertIsNotNone(c.classification(self.project,(old/'worker_1234_1.err').relative_to(self.project).as_posix(),self.stages,4))
        for p in [new/'worker_1234_1.err',old/'worker_9999_1.err',old/'worker_1234_4.out',
                  old/'task.json',old/'submission.json',self.branch/'logs/control_1234.err']:
            self.assertIsNone(c.classification(self.project,p.relative_to(self.project).as_posix(),self.stages,4))
        self.assertIsNotNone(c.classification(self.project,c.WORKFLOW+'/gene_locks/001_T.lock',self.stages,4))
        self.assertIsNone(c.classification(self.project,c.WORKFLOW+'/gene_locks/003_T.lock',self.stages,4))

    def test_path_traversal_rejected(self):
        for rel in ['../outside','/outside','foo/../../outside','foo\\outside']:
            with self.assertRaises(RuntimeError): c.safe_path(self.project,rel)

    def test_symlink_rejected(self):
        target=self.base/'outside'; target.mkdir(); put(target/'T.rds')
        link=self.project/'link'
        try: link.symlink_to(target, target_is_directory=True)
        except OSError: self.skipTest('This account cannot create symlinks')
        with self.assertRaises(RuntimeError): c.safe_path(self.project,'link/T.rds')
        with self.assertRaises(RuntimeError): list(c.walk_files(link))

    def test_archive_roundtrip_and_all_directories_preserved(self):
        unit,p=self.select('results_slide_prior_em/iteration_000/results/T.rds',b'actual data\x00\xff')
        empty=p.parent/'keep_empty'; empty.mkdir()
        before={q.relative_to(self.project) for q in self.project.rglob('*') if q.is_dir()}
        self.pack(unit)
        c.unlink_unit(self.project,self.archive,self.db,unit,self.stages,4,lambda:None)
        self.assertFalse(p.exists())
        after={q.relative_to(self.project) for q in self.project.rglob('*') if q.is_dir()}
        self.assertEqual(before,after)
        with tarfile.open(str(self.archive/(unit+'.tar'))) as f:
            m=f.next(); self.assertEqual(f.extractfile(m).read(),b'actual data\x00\xff')

    def test_corrupt_archive_blocks_unlink(self):
        unit,p=self.select('results_slide_prior_em/iteration_001/logs/worker.err',b'unique_payload_1234')
        c.archive_unit(self.project,self.archive,self.db,unit,lambda:None)
        f=self.archive/(unit+'.tar'); data=f.read_bytes().replace(b'unique_payload_1234',b'CORRUPT_payload_123')
        f.write_bytes(data)
        with self.assertRaises(RuntimeError): c.verify_archive(self.archive,self.db,unit)
        self.assertTrue(p.exists())

    def test_changed_source_blocks_unlink(self):
        unit,p=self.select('results_slide_prior_em/iteration_002/results/T.rds')
        self.pack(unit); p.write_bytes(b'new changed content')
        with self.assertRaises(RuntimeError): c.unlink_unit(self.project,self.archive,self.db,unit,self.stages,4,lambda:None)
        self.assertTrue(p.exists())

    def test_partial_unlink_restart_reverifies_archive(self):
        for i in range(1005):
            self.select('results_slide_prior_em/iteration_003/logs/g%04d.out'%i)
        self.pack('iteration_003')
        calls=[0]
        def fail_after_checkpoint():
            calls[0]+=1
            if calls[0]==2: raise RuntimeError('simulated interruption')
        with self.assertRaises(RuntimeError):
            c.unlink_unit(self.project,self.archive,self.db,'iteration_003',self.stages,4,fail_after_checkpoint)
        self.assertEqual(self.db.execute('SELECT sum(removed) FROM files').fetchone()[0],1000)
        # Simulate a crash after one more unlink but before its SQLite update.
        (self.root/'iteration_003/logs/g1000.out').unlink()
        c.verify_archive(self.archive,self.db,'iteration_003')
        c.unlink_unit(self.project,self.archive,self.db,'iteration_003',self.stages,4,lambda:None)
        self.assertEqual(self.db.execute('SELECT sum(removed) FROM files').fetchone()[0],1005)

    def test_sqlite_cursor_across_commit_boundaries(self):
        # Cross both the archive (5,000) and unlink (1,000) transaction boundaries.
        for i in range(5007):
            self.select('results_slide_prior_em/iteration_004/logs/g%04d.err'%i)
        with contextlib.redirect_stdout(io.StringIO()):
            self.pack('iteration_004')
            c.unlink_unit(self.project,self.archive,self.db,'iteration_004',self.stages,4,lambda:None)
        self.assertEqual(self.db.execute('SELECT count(*),sum(removed) FROM files').fetchone()[:],(5007,5007))

    def test_queue_failures_fail_closed(self):
        with patch.dict(os.environ,{'USER':'test','SLURM_JOB_ID':'99'}):
            with patch.object(c.subprocess,'check_output',return_value='99|cleanup|RUNNING|None|/tmp|/tmp/job\n1|old|PENDING|JobHeldUser|/tmp|/tmp/job\n'):
                c.quiet_queue()
            for queue in ['1|worker|RUNNING|None|/tmp|/tmp/job\n','1|controller|PENDING|BeginTime|/tmp|/tmp/job\n','bad-format\n']:
                with patch.object(c.subprocess,'check_output',return_value=queue):
                    with self.assertRaises(RuntimeError): c.quiet_queue()
            with patch.object(c.subprocess,'check_output',side_effect=subprocess.TimeoutExpired('squeue',60)):
                with self.assertRaises(subprocess.TimeoutExpired): c.quiet_queue()

    def test_manifest_fingerprint_stable_after_reopen(self):
        self.select('results_slide_prior_em/iteration_000/logs/T.out')
        before=c.digest(self.archive/'manifest.sqlite'); self.db.close(); self.db=c.database(self.archive)
        self.assertEqual(before,c.digest(self.archive/'manifest.sqlite'))

    def fixture(self):
        with (self.branch/'stages.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=['stage','iteration','batch','directory']); w.writeheader(); w.writerows(self.stages.values())
        put(self.branch/'progress.csv',b'stage\n4\n')
        put(self.branch/'config.json',b'{}'); put(self.branch/'seed/READY.json',b'{}')
        put(self.branch/'frozen_inputs.json',b'{}')
        put(self.root/'iteration_024/results/warm.rds')
        put(self.root/'iteration_024/priors.csv',b'tissue,weight\nKidney,1\nMuscle,1\n')
        subprocess.check_call([os.environ.get('RSCRIPT','Rscript'),'--vanilla',str(HERE/'make_fixture.R'),str(self.project)],stdout=subprocess.DEVNULL)

    def test_R_inspection_and_end_to_end_plan_apply(self):
        self.fixture()
        old=self.root/'iteration_000/recovery/parallel/summaries/T.rds'; put(old)
        put(self.root/'iteration_000/logs/x.out'); put(self.root/'iteration_000/prior_history.csv')
        for i in [23,24,25,26]: put(self.root/('iteration_%03d'%i)/'logs/keep.err')
        put(self.project/'results_em/iteration_018/results/keep.rds')
        td=self.task(1,1); put(td/'worker_1234_1.out'); put(td/'worker_1234_1.err')
        dirs={p.relative_to(self.project) for p in self.project.rglob('*') if p.is_dir()}
        original={p.relative_to(self.project):c.digest(p) for p in self.project.rglob('*') if p.is_file()}
        with patch.object(c,'quiet_queue'), contextlib.redirect_stdout(io.StringIO()):
            c.plan(self.project,self.archive,self.db,self.stages,4)
            selected={Path(r[0]) for r in self.db.execute('SELECT path FROM files')}
            self.assertEqual(len(selected),4)
            c.apply(self.project,self.archive,self.db,self.stages,4)
            c.apply(self.project,self.archive,self.db,self.stages,4)  # Idempotent re-entry.
        self.assertEqual(dirs,{p.relative_to(self.project) for p in self.project.rglob('*') if p.is_dir()})
        for rel,sha in original.items():
            if rel in selected: self.assertFalse((self.project/rel).exists())
            else: self.assertEqual(c.digest(self.project/rel),sha,str(rel))
        self.assertTrue(c.read(self.archive/'COMPLETE.json')['current_restart_verified'])

    def test_R_missing_warm_start_aborts(self):
        self.fixture(); (self.root/'iteration_024/results/warm.rds').unlink()
        with self.assertRaises(subprocess.CalledProcessError): c.inspect(self.project,self.archive,'missing')

    def test_R_old_warm_reference_aborts(self):
        self.fixture()
        # Same length path replacement redirects the serialized warm starts into protected-to-clean 022.
        script=self.base/'old.R'
        script.write_text('a<-commandArgs(TRUE);p<-a[1];b<-file.path(p,"workflows/slider_online_015_025");'
            's<-readRDS(file.path(b,"state.rds"));'
            's$latest$path<-file.path(p,"results_slide_prior_em/iteration_022/results/old.rds");'
            'saveRDS(s,file.path(b,"state.rds"));'
            'unlink(file.path(p,"results_slide_prior_em/iteration_025/batches/batch_01/input.rds"))')
        put(self.root/'iteration_022/results/old.rds')
        subprocess.check_call([os.environ.get('RSCRIPT','Rscript'),'--vanilla',str(script),str(self.project)])
        with self.assertRaises(subprocess.CalledProcessError): c.inspect(self.project,self.archive,'old_warm')

    def test_changed_guard_aborts_before_deletion(self):
        unit,p=self.select('results_slide_prior_em/iteration_000/logs/T.out')
        guard=self.project/'state.rds'; put(guard)
        c.atomic(self.archive/'guards.json',{str(guard):c.digest(guard)})
        guard.write_bytes(b'changed')
        with self.assertRaises(RuntimeError): c.verify_guards(self.archive)
        self.assertTrue(p.exists())

    def test_version_and_pending_submission_guards(self):
        self.fixture()
        expected={}
        for name in c.EXPECTED:
            p=self.branch/'code'/name; put(p); expected[name]=c.digest(p)
        with patch.dict(c.EXPECTED,expected,clear=True):
            self.assertEqual(c.verify_runtime(self.project)[1],4)
            put(self.branch/'pending_submission.json',b'{}')
            with self.assertRaises(RuntimeError): c.verify_runtime(self.project)
            (self.branch/'pending_submission.json').unlink()
            put(self.branch/'code/engine.R',b'changed code')
            with self.assertRaises(RuntimeError): c.verify_runtime(self.project)

    def test_forged_unit_completion_cannot_finish(self):
        self.fixture(); put(self.root/'iteration_000/logs/T.out')
        with patch.object(c,'quiet_queue'),contextlib.redirect_stdout(io.StringIO()):
            c.plan(self.project,self.archive,self.db,self.stages,4)
            c.atomic(self.archive/'iteration_000.COMPLETE.json',{})
            with self.assertRaises(RuntimeError): c.apply(self.project,self.archive,self.db,self.stages,4)
        self.assertTrue((self.root/'iteration_000/logs/T.out').exists())
        self.assertFalse((self.archive/'COMPLETE.json').exists())


if __name__=='__main__': unittest.main(verbosity=2)

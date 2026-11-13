import contextlib,copy,hashlib,json,os,sys,tempfile,unittest
from pathlib import Path
from unittest import mock
CODE=Path(__file__).resolve().parents[1]/'runtime';sys.path.insert(0,str(CODE))
import run
import minibatch as mb
import experiment as ex

@contextlib.contextmanager
def unlocked():
    yield

class RunnerTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)
        mb.atomic(self.root/'config.json',dict(id='fixture',workers=298))
    def tearDown(self):self.tmp.cleanup()
    def test_receipt_foreign_input_rejected(self):
        d=self.root/'evaluations/eval_1';d.mkdir(parents=True);(d/'input.rds').write_bytes(b'input')
        mb.atomic(d/'receipts/T.json',dict(gene='T',input_sha256='wrong',files={}))
        with self.assertRaises(RuntimeError):run.check_receipt(self.root,d,'T')
    def test_receipt_t_f_strings_and_modified_result(self):
        d=self.root/'evaluations/eval_1';d.mkdir(parents=True);(d/'input.rds').write_bytes(b'input')
        for g in ('T','F'):
            p=d/(g+'.rds');p.write_bytes(b'fit')
            mb.atomic(d/'receipts'/(g+'.json'),dict(gene=g,input_sha256=mb.sha(d/'input.rds'),files={p.name:dict(stamp=mb.stamp(p))}))
            self.assertTrue(run.check_receipt(self.root,d,g))
        (d/'T.rds').write_bytes(b'changed')
        with self.assertRaises(RuntimeError):run.check_receipt(self.root,d,'T')
    def test_current_stage_only_task_lookup(self):
        d=self.root/'evaluations/eval_1';td=self.root/'tasks/task_001'
        task=dict(stage=1,genes=['T','F']);mb.atomic(td/'submission.json',dict(job='99',task=task))
        mb.atomic(d/'task_index.json',[str(td)])
        # A corrupt historical receipt is irrelevant to current-stage scheduling.
        hist=self.root/'tasks/task_old';hist.mkdir();(hist/'submission.json').write_text('bad json')
        rows=[dict(name='slide_online_f_fixture',job='99_2',array='99')]
        active,attempts,n=run.active_assignments(self.root,d,rows,1)
        self.assertEqual(active,{'F'});self.assertEqual(attempts,{'T':1,'F':1});self.assertEqual(n,1)
    def test_unknown_array_is_not_resubmitted(self):
        d=self.root/'evaluations/eval_1';d.mkdir(parents=True)
        with self.assertRaises(RuntimeError):run.active_assignments(self.root,d,[dict(name='slide_online_f_fixture',job='99_1',array='99')],1)
    def test_cleanup_preserves_current_warm_and_histories(self):
        state=dict(arms=[dict(warm=str(self.root/'evaluations/eval_2'))],current=dict(directory=str(self.root/'evaluations/eval_3')))
        for i in (1,2,3):
            d=self.root/'evaluations'/('eval_'+str(i));(d/'results').mkdir(parents=True)
            (d/'results/T.rds').write_bytes(b'fit');mb.atomic(d/'aggregate.json',{})
            (d/'audit.csv').write_text('history');(d/'input.rds').write_bytes(b'input')
        run.cleanup(self.root,state);run.cleanup(self.root,state)
        self.assertFalse((self.root/'evaluations/eval_1/results/T.rds').exists())
        for i in (2,3):self.assertTrue((self.root/('evaluations/eval_'+str(i)+'/results/T.rds')).exists())
        self.assertTrue((self.root/'evaluations/eval_1/audit.csv').exists())
    def test_cleanup_unknown_file_not_deleted(self):
        d=self.root/'evaluations/eval_1';(d/'results').mkdir(parents=True)
        (d/'results/precious.txt').write_text('retain');mb.atomic(d/'aggregate.json',{})
        with self.assertRaises(RuntimeError):run.cleanup(self.root,dict(arms=[],current=None))
        self.assertTrue((d/'results/precious.txt').exists())
    def test_cleanup_retains_each_gene_warm_start_across_batches(self):
        dirs=[]
        for i in (1,2,3):
            d=self.root/('evaluations/eval_'+str(i));(d/'results').mkdir(parents=True)
            (d/'results/T.rds').write_bytes(b'fit');(d/'results/.two_write_ab123').write_bytes(b'interrupted')
            mb.atomic(d/'aggregate.json',{});dirs.append(str(d))
        s=dict(arms=[dict(warm_by_gene={'T':dirs[0],'F':dirs[1]})],current=dict(directory=dirs[2],warm_paths={}))
        run.cleanup(self.root,s)
        self.assertTrue(all((Path(d)/'results/T.rds').exists() for d in dirs))
        s['arms'][0]['warm_by_gene']['T']=dirs[1]
        run.cleanup(self.root,s)
        self.assertFalse((Path(dirs[0])/'results/T.rds').exists())
        self.assertFalse((Path(dirs[0])/'results/.two_write_ab123').exists())
        self.assertTrue((Path(dirs[1])/'results/T.rds').exists())
    def test_cleanup_refuses_redirected_evaluation_directory(self):
        d=self.root/'evaluations/eval_1';(d/'results').mkdir(parents=True)
        (d/'results/T.rds').write_bytes(b'retain');mb.atomic(d/'aggregate.json',{})
        with mock.patch.object(Path,'is_symlink',lambda p:p==d):
            with self.assertRaises(RuntimeError):run.cleanup(self.root,dict(arms=[],current=None))
        self.assertTrue((d/'results/T.rds').exists())
    def test_initial_prior_is_in_published_history(self):
        s=ex.initialize([dict(name='Kidney',study='A',tissue='Kidney',grid=[-1,0,1],weights=[.2,.5,.3],genes=['T'])])
        run.publish(self.root,s)
        rows=mb.csvrows(self.root/'studies/A/Kidney/prior_history.csv')
        self.assertEqual([float(r['weight']) for r in rows],[.2,.5,.3])
        self.assertTrue(all(r['cycle']=='0' and r['method']=='initialization' for r in rows))
    def test_worker_capacity_counts_held_old_and_successor(self):
        d=self.root/'evaluations/eval_1';d.mkdir(parents=True);(d/'input.rds').write_bytes(b'prior')
        ev=dict(directory=str(d),genes=['g'+str(i) for i in range(400)],stage=1,name='Kidney')
        rows=[dict(name=n) for n in ('original_held','this_controller','next_controller')]
        with mock.patch.object(run,'prepare_input',return_value=d),mock.patch.object(run,'active_assignments',return_value=(set(),{},0)),mock.patch.object(mb,'safe_window',return_value=True),mock.patch.object(mb,'submission_budget',return_value=300),mock.patch.object(mb,'submit') as submit:
            self.assertFalse(run.submit_work(self.root,ev,rows))
            self.assertEqual(len(submit.call_args[0][3]['genes']),297)
    def test_controller_reserves_successor_before_expensive_work(self):
        prep=dict(stage=0,directory=str(self.root/'cache/prepared'),genes=['T'])
        mb.atomic(self.root/'preparation.json',prep);calls=[]
        with mock.patch.object(mb,'verify_code'),mock.patch.object(mb,'lock',return_value=unlocked()),mock.patch.object(mb,'queue',return_value=[]),mock.patch.object(mb,'submit',side_effect=lambda *a,**k:calls.append('successor')),mock.patch.object(run,'submit_work',side_effect=lambda *a:calls.append('work')),mock.patch.dict(os.environ,{'SLURM_JOB_ID':'123'}):
            run.control(self.root)
        self.assertEqual(calls,['successor','work'])

if __name__=='__main__':unittest.main()

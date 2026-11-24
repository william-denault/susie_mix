import ast, contextlib, importlib.util, os, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import patch

CODE=Path(os.environ.get('ONLINE_ZERO_RUNTIME','output/slider_prior_informed_online_zero_v2_2026-11-17/runtime')).resolve()
spec=importlib.util.spec_from_file_location('online_zero_test_runtime',CODE/'minibatch.py')
mb=importlib.util.module_from_spec(spec);sys.modules[spec.name]=mb;spec.loader.exec_module(mb)

@contextlib.contextmanager
def unlocked(path):yield

class RuntimeTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='online-zero-');self.project=Path(self.temp.name)
        self.branch=self.project/'workflows/slider_prior_informed_em';self.branch.mkdir(parents=True)
        self.cfg=dict(source=str(self.project),branch=str(self.branch),id='test123',passes=10,
                      batch_size=300,seed=20261116,rho=.8,workers=298,poll_seconds=60)
        mb.atomic(self.branch/'config.json',self.cfg)
    def tearDown(self):self.temp.cleanup()
    def test_frozen_full_cohort_plan(self):
        genes=['G%05d'%i for i in range(18263)];rows=mb.make_plan(self.branch,genes)
        self.assertEqual(len(rows),610)
        for i in range(10):
            current=[r for r in rows if r['iteration']==i]
            self.assertEqual(len(current),61);self.assertEqual({r['phase'] for r in current},{'minibatch'})
            self.assertEqual({r['rho'] for r in current},{.8})
            batches=[(self.branch/r['genes_file']).read_text().splitlines() for r in current]
            self.assertEqual(sorted(sum(batches,[])),genes)
            self.assertEqual(sorted(map(len,batches)),[299]*37+[300]*24)
        self.assertNotEqual((self.branch/rows[0]['genes_file']).read_text().splitlines(),genes[:300])
        self.assertEqual(mb.make_plan(self.branch,genes),rows)
    def test_one_successor_per_allocation(self):
        mb.SUCCESSOR_FOR=None
        with patch.object(mb,'submission_queue',return_value=[]) as q,patch.object(mb,'submit') as submit:
            mb.ensure_controller_successor(self.branch,'123');mb.ensure_controller_successor(self.branch,'123')
            self.assertEqual(submit.call_count,1);self.assertEqual(q.call_count,1)
            mb.ensure_controller_successor(self.branch,'124');self.assertEqual(submit.call_count,2)
    def test_resident_poll_then_stop(self):
        calls=[]
        def step(branch):
            calls.append(1)
            if len(calls)==2:mb.atomic(branch/'DONE.json',{})
        with patch.object(mb,'control_once',side_effect=step),patch.object(mb.time,'sleep') as sleep:
            mb.control(self.branch);sleep.assert_called_once_with(60)
        self.assertEqual(len(calls),2)
        self.assertTrue((self.branch/'heartbeat.json').exists())
    def test_prepares_and_publishes_only_when_stage_changes(self):
        mb.PREPARED_STAGE=None
        with patch.object(mb,'rrun') as rrun:
            mb.prepare_stage_once(self.branch,dict(stage=1))
            mb.prepare_stage_once(self.branch,dict(stage=1))
            self.assertEqual(rrun.call_count,2)
            mb.prepare_stage_once(self.branch,dict(stage=2))
            self.assertEqual(rrun.call_count,4)
    def run_tick(self,done,active):
        genes=['G%03d'%i for i in range(300)];branch=self.branch
        d=self.project/'results_slide_prior_informed_em/iteration_000/batches/batch_001';d.mkdir(parents=True)
        (d/'input.rds').write_bytes(b'frozen')
        (branch/'plan').mkdir();(branch/'plan/a.txt').write_text('\n'.join(genes)+'\n')
        mb.writecsv(branch/'progress.csv',[dict(stage=0)])
        row=dict(stage=1,phase='minibatch',iteration=0,batch=1,rho=.8,directory=str(d),genes_file='plan/a.txt',**{'pass':1})
        mb.writecsv(branch/'stages.csv',[row])
        # 200 active workers plus controller/successor and an unrelated held job.
        rows=[dict(name='other',state='RUNNING') for _ in range(len(active)+3)]
        with contextlib.ExitStack() as stack:
            mb.PREPARED_STAGE=None
            for name in ('verify_code','assert_owned_iteration','ensure_controller_successor'):
                stack.enter_context(patch.object(mb,name))
            stack.enter_context(patch.dict(os.environ,SLURM_JOB_ID='100'))
            stack.enter_context(patch.object(mb,'lock',side_effect=unlocked))
            stack.enter_context(patch.object(mb,'seed_run',return_value=True))
            stack.enter_context(patch.object(mb,'queue',return_value=rows))
            stack.enter_context(patch.object(mb,'legacy_jobs',return_value=[]))
            stack.enter_context(patch.object(mb,'submission_queue',return_value=rows))
            stack.enter_context(patch.object(mb,'active_assignments',return_value=(set(active),{},len(active))))
            stack.enter_context(patch.object(mb,'is_done',side_effect=lambda b,d,g:g in done))
            submit=stack.enter_context(patch.object(mb,'submit'))
            rrun=stack.enter_context(patch.object(mb,'rrun'))
            # The mature ordering helper defaults to preserving this shuffled batch.
            import sys
            stack.enter_context(patch.dict(sys.modules,runtime_order=type('Order',(),{'pending_order':staticmethod(lambda b,m,p:p)})()))
            mb.control_once(branch)
            return submit.call_args_list,rrun.call_args_list
    def test_refills_only_current_batch_and_respects_slots(self):
        genes=['G%03d'%i for i in range(300)]
        submissions,_=self.run_tick(set(genes[:50]),genes[50:250])
        self.assertEqual(len(submissions),1)
        task=submissions[0].kwargs['task'];self.assertEqual(task['genes'],genes[250:])
        self.assertEqual(task['stage'],1)
    def test_waits_for_last_genes_before_prior_update(self):
        genes=['G%03d'%i for i in range(300)]
        submissions,rruns=self.run_tick(set(genes[:298]),genes[298:])
        self.assertFalse(submissions);self.assertNotIn('commit',[c.args[1] for c in rruns])
    def test_commit_only_when_all_done_and_no_worker_active(self):
        genes=['G%03d'%i for i in range(300)]
        submissions,rruns=self.run_tick(set(genes),[])
        self.assertFalse(submissions);self.assertEqual([c.args[1] for c in rruns].count('commit'),1)
    def test_held_job_counts_and_unheld_controller_blocks(self):
        held=dict(name='slide_online_c_old',state='PENDING',reason='JobHeldUser')
        self.assertTrue(mb.safe_window([held],self.cfg));self.assertEqual(mb.submission_budget([held],self.cfg),299)
        self.assertFalse(mb.safe_window([dict(held,state='RUNNING')],self.cfg))
    def test_launch_does_not_duplicate_active_or_ambiguous_jobs(self):
        from argparse import Namespace
        args=Namespace(source=str(self.project),branch=str(self.branch),resume=False)
        (self.branch/'code').mkdir();(self.branch/'code/SHA256SUMS').write_bytes(b'test')
        cfg=dict(self.cfg,mode='online_from_zero',bundle_sha256=mb.sha(self.branch/'code/SHA256SUMS'))
        mb.atomic(self.branch/'config.json',cfg);mb.atomic(self.branch/'MIGRATED_ONLINE_ZERO.json',{})
        with patch.object(mb,'verify_code'),patch.object(mb,'lock',side_effect=unlocked),\
             patch.object(mb,'queue',return_value=[dict(name=mb.names(cfg)[1])]),patch.object(mb,'submit') as submit:
            mb.launch(args);submit.assert_not_called()
            mb.atomic(self.branch/'pending_submission.json',{})
            with self.assertRaisesRegex(RuntimeError,'Unresolved submission'):mb.launch(args)
            submit.assert_not_called()
    def test_python36_and_manifest(self):
        for p in CODE.glob('*.py'):ast.parse(p.read_text(),feature_version=(3,6))
        mb.verify_code(CODE)

if __name__=='__main__':unittest.main()

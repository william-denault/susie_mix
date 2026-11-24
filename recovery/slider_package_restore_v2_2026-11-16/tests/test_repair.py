import ast, contextlib, importlib.util, os, shutil, sys, tempfile, time, types, unittest
from pathlib import Path
from unittest.mock import patch
HERE=Path(__file__).resolve().parents[1];ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE))
import repair as r


class RepairTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(prefix='package_repair_',dir=str(ROOT/'tmp'))
        self.root=Path(self.tmp.name).resolve();self.project=self.root/'project'
        self.b=self.project/'workflows/slider_online_015_025';self.b.mkdir(parents=True)
        shutil.copytree(ROOT/'output/slider_online_taper_025_030_2026-11-10/runtime',self.b/'code')
        self.mb=r.runtime(self.b);self.state=r.state_dir(self.b);self.state.mkdir(parents=True)
        self.d=self.project/'results_slide_prior_em/iteration_025/batches/batch_44';self.d.mkdir(parents=True)
        self.results=self.project/'results_slide_prior_em/iteration_025/results';self.results.mkdir()
        (self.d/'input.rds').write_bytes(b'frozen input')
        self.genes=['NPS']+['G%03d'%i for i in range(298)]
        (self.b/'plan').mkdir();(self.b/'plan/genes.txt').write_text('\n'.join(self.genes)+'\n')
        cfg=dict(source=str(self.project),id='test',workers=298,bundle_sha256=r.sha(HERE/'baseline_SHA256SUMS'))
        r.atomic(self.b/'config.json',cfg)
        for name in ('model.rds','state.rds'):(self.b/name).write_bytes(b'frozen scientific data')
        self.mb.writecsv(self.b/'progress.csv',[dict(stage=197)])
        stages=[]
        for i in range(1,216):
            stages.append(dict(stage=i,iteration=25,batch=i-154,phase='minibatch',rho=.8,
                directory='../../results_slide_prior_em/iteration_025/batches/batch_44',genes_file='plan/genes.txt',
                results_dir='../../results_slide_prior_em/iteration_025/results'))
        for iteration in range(26,31):
            for batch in range(1,62):
                stages.append(dict(stage=len(stages)+1,iteration=iteration,batch=batch,phase='minibatch',rho=.8,
                                   directory='unused',genes_file='plan/genes.txt'))
        self.mb.writecsv(self.b/'stages.csv',stages)
        r.atomic(self.b/'frozen_inputs.json',{name:r.sha(self.b/name) for name in ('model.rds','config.json','stages.csv')})
        r.atomic(self.b/'ERROR.json',dict(error='Three worker attempts exhausted; no genes skipped: NPS',job='50201812'))
        r.atomic(self.b/'last_controller.json',dict(kind='controller',job='50202111',time=0))
        td=self.b/'tasks/task_000001';td.mkdir(parents=True)
        task=dict(stage=198,stage_dir=str(self.d),directory=str(td),genes=self.genes,input_sha256=r.sha(self.d/'input.rds'))
        r.atomic(td/'task.json',task);r.atomic(td/'submission.json',dict(kind='workers',task=task,job='100'))
        for i in range(1,300):(td/('worker_100_%d.err'%i)).write_text('Error in mb_worker: Wrong gene or changed R packages\nExecution halted\n')
        self.old=td;self.done=set();self.submitted=[]

    def tearDown(self):
        assert (ROOT/'tmp').resolve() in self.root.parents
        self.tmp.cleanup()

    def plan(self):
        with patch.object(self.mb,'queue',return_value=[]):return r.audit(self.b,self.mb)

    def test_audit_binds_all_299_startup_failures(self):
        plan=self.plan()
        self.assertEqual(plan['todo'],self.genes)
        self.assertEqual(len(plan['attempts']),299)
        self.assertEqual(plan['stage'],198)

    def partial_history(self):
        task=r.read(self.old/'task.json');task['genes']=self.genes[:20]
        r.atomic(self.old/'task.json',task)
        r.atomic(self.old/'submission.json',dict(kind='workers',task=task,job='100'))
        for index in range(21,300):(self.old/('worker_100_%d.err'%index)).unlink()
        for n in (2,3):
            td=self.b/('tasks/task_%06d'%n);td.mkdir()
            subtask=dict(task,directory=str(td));job=str(99+n)
            r.atomic(td/'task.json',subtask)
            r.atomic(td/'submission.json',dict(kind='workers',task=subtask,job=job))
            for index in range(1,21):
                (td/('worker_%s_%d.err'%(job,index))).write_text('Error in mb_worker: Wrong gene or changed R packages\nExecution halted\n')

    def test_partial_dispatch_allows_first_attempts_after_three_subset_failures(self):
        self.partial_history();plan=self.plan()
        self.assertEqual(plan['retry_genes'],self.genes[:20])
        self.assertEqual(plan['first_attempt_genes'],self.genes[20:])
        self.assertEqual(plan['todo'],self.genes)
        self.assertTrue(all(len(plan['attempts'][g])==3 for g in plan['retry_genes']))
        self.assertTrue(all(not plan['attempts'][g] for g in plan['first_attempt_genes']))

    def test_partial_dispatch_submits_all_once_and_hands_off(self):
        self.partial_history();plan=self.plan()
        original={p:r.sha(p) for p in (self.b/'tasks').glob('task_*/*')}
        with self.retry_mocks([]):
            r.run_retries(self.b,plan,self.mb)
            r.continue_em(self.b,self.state,plan,self.mb)
            r.continue_em(self.b,self.state,plan,self.mb)
        assigned=[g for kind,task in self.submitted if task for g in task['genes']]
        self.assertEqual(len(assigned),299);self.assertEqual(set(assigned),set(self.genes))
        self.assertEqual(sum(kind=='controller' for kind,_ in self.submitted),1)
        self.assertEqual({p:r.sha(p) for p in original},original)

    def test_partial_dispatch_still_rejects_missing_registered_failure_log(self):
        self.partial_history();(self.old/'worker_100_2.err').unlink()
        with self.assertRaisesRegex(RuntimeError,'Missing failure log for submitted gene'):self.plan()

    def test_partial_dispatch_rejects_unregistered_task(self):
        self.partial_history();(self.old/'submission.json').unlink()
        with self.assertRaisesRegex(RuntimeError,'Unregistered batch-44 task'):self.plan()

    def test_never_submitted_gene_cannot_have_a_worker_attempt_record(self):
        self.partial_history();(self.d/'attempts').mkdir()
        (self.d/'attempts'/(self.genes[20]+'_900.json')).write_text('{}')
        with self.assertRaisesRegex(RuntimeError,'Unregistered work exists'):self.plan()

    def test_never_submitted_gene_cannot_have_an_unregistered_result(self):
        self.partial_history();(self.results/(self.genes[20]+'.rds')).write_bytes(b'unregistered')
        with self.assertRaisesRegex(RuntimeError,'Unregistered work exists'):self.plan()

    def test_no_logged_package_failure_is_not_eligible_for_this_repair(self):
        task=r.read(self.old/'task.json');task['stage']=197
        r.atomic(self.old/'task.json',task)
        with self.assertRaisesRegex(RuntimeError,'No audited package-check failure'):self.plan()

    def test_other_error_not_excused(self):
        (self.old/'worker_100_20.err').write_text('Error: a numerical failure')
        with self.assertRaisesRegex(RuntimeError,'Different/missing failure'):self.plan()

    def test_input_or_registration_changes_block(self):
        task=r.read(self.old/'task.json');task['input_sha256']='wrong'
        r.atomic(self.old/'task.json',task)
        with self.assertRaisesRegex(RuntimeError,'registration/input'):self.plan()

    def test_successful_saved_gene_not_refit(self):
        with patch.object(self.mb,'queue',return_value=[]),patch.object(self.mb,'is_done',side_effect=lambda b,d,g:g=='NPS'):
            plan=r.audit(self.b,self.mb)
        self.assertNotIn('NPS',plan['todo']);self.assertEqual(len(plan['todo']),298)

    def test_frozen_model_unchanged_required(self):
        plan=self.plan();(self.b/'model.rds').write_text('changed')
        with self.assertRaisesRegex(RuntimeError,'Frozen analysis changed'):r.same_guards(plan)

    def fake_submit(self,branch,kind,rows,task=None,dependency=None):
        job=str(200+len(self.submitted));self.submitted.append((kind,task))
        self.assertLessEqual(len(rows)+(len(task['genes']) if task else 1),300)
        if task:
            r.atomic(Path(task['directory'])/'submission.json',dict(kind=kind,task=task,job=job))
            self.done.update(task['genes'])
        else:
            r.atomic(branch/'last_controller.json',dict(kind='controller',job=job,time=time.time(),
                     command=[str(branch/'code/controller_job'),str(branch)]))
        return job

    @contextlib.contextmanager
    def retry_mocks(self,rows):
        with patch.object(self.mb,'queue',return_value=rows),patch.object(self.mb,'submission_queue',return_value=rows), \
             patch.object(self.mb,'active_assignments',return_value=(set(),{},0)), \
             patch.object(self.mb,'is_done',side_effect=lambda b,d,g:g in self.done), \
             patch.object(self.mb,'submit',side_effect=self.fake_submit), \
             patch.object(self.mb,'lock',side_effect=lambda p:contextlib.nullcontext()), \
             patch.object(r.time,'sleep',side_effect=AssertionError('unexpected wait')):
            yield

    def test_one_retry_each_shared_job_cap_and_then_continue(self):
        plan=self.plan();original={p:r.sha(p) for p in self.old.iterdir()}
        rows=[dict(job=str(i),name='unrelated',state='RUNNING') for i in range(4)]
        with self.retry_mocks(rows):
            r.run_retries(self.b,plan,self.mb)
            r.continue_em(self.b,self.state,plan,self.mb)
            r.continue_em(self.b,self.state,plan,self.mb)
        self.assertEqual([len(task['genes']) for kind,task in self.submitted if task],[296,3])
        self.assertEqual(sum(kind=='controller' for kind,_ in self.submitted),1)
        self.assertEqual({p:r.sha(p) for p in self.old.iterdir()},original)
        self.assertEqual(self.done,set(self.genes));self.assertFalse((self.b/'ERROR.json').exists())
        self.assertEqual(r.sha(self.state/'cleared_ERROR.json'),plan['error_sha256'])

    def test_unsubmitted_retry_task_is_reused(self):
        plan=self.plan();td=self.b/'tasks/task_000002';td.mkdir()
        task=dict(stage=198,stage_dir=str(self.d),directory=str(td),genes=self.genes[:10],input_sha256=plan['input_sha256'])
        r.atomic(td/'task.json',task);r.atomic(td/'package_retry.json',dict(tag=r.TAG,input_sha256=plan['input_sha256']))
        with self.retry_mocks([]):r.run_retries(self.b,plan,self.mb)
        self.assertEqual(self.submitted[0][1]['directory'],str(td))
        self.assertEqual(len(self.done),299)

    def test_duplicate_retry_gene_refused(self):
        plan=self.plan()
        for n in (2,3):
            td=self.b/('tasks/task_%06d'%n);td.mkdir()
            r.atomic(td/'task.json',dict(stage=198,input_sha256=plan['input_sha256'],genes=['NPS']))
            r.atomic(td/'package_retry.json',dict(tag=r.TAG,input_sha256=plan['input_sha256']))
        with self.assertRaisesRegex(RuntimeError,'Duplicate/foreign'):r.retry_tasks(self.b,plan,self.mb)

    def test_failed_extra_attempt_never_repeated(self):
        plan=self.plan()
        with self.retry_mocks([]),patch.object(r,'all_terminal',return_value=True), \
             patch.object(self.mb,'is_done',return_value=False):
            with self.assertRaisesRegex(RuntimeError,'One-time package retry failed'):r.run_retries(self.b,plan,self.mb)
        self.assertTrue((self.b/'ERROR.json').exists())
        self.assertEqual(sum(len(t['genes']) for _,t in self.submitted),299)

    def test_controller_receipt_adopted_after_interruption(self):
        plan=self.plan();r.atomic(self.state/'READY_TO_CONTINUE.json',dict(time=time.time()))
        self.fake_submit(self.b,'controller',[])
        self.assertTrue(r.adopt_continuation(self.b,self.state,plan))
        self.assertEqual(r.read(self.state/'CONTINUED.json')['job'],'200')

    def test_controller_positive_receipt_reconciles_matching_pending_marker(self):
        plan=self.plan();r.atomic(self.state/'READY_TO_CONTINUE.json',dict(time=time.time()))
        self.fake_submit(self.b,'controller',[])
        pending=r.read(self.b/'last_controller.json');pending.pop('job')
        r.atomic(self.b/'pending_submission.json',pending)
        self.assertTrue(r.adopt_continuation(self.b,self.state,plan))
        self.assertFalse((self.b/'pending_submission.json').exists())

    def test_error_moved_but_controller_not_submitted_can_resume(self):
        plan=self.plan();r.atomic(self.state/'READY_TO_CONTINUE.json',dict(time=time.time()))
        os.replace(str(self.b/'ERROR.json'),str(self.state/'cleared_ERROR.json'))
        with self.retry_mocks([]):r.continue_em(self.b,self.state,plan,self.mb)
        self.assertEqual(len(self.submitted),1)

    def test_package_failure_prevents_any_worker_retry(self):
        plan=self.plan();r.atomic(self.state/'PLAN.json',plan)
        with patch.object(r,'verify_manifest'),patch.object(r,'runtime',return_value=self.mb), \
             patch.object(self.mb,'lock',side_effect=lambda p:contextlib.nullcontext()), \
             patch.object(r,'install_environment',side_effect=RuntimeError('versions differ')), \
             patch.object(r,'run_retries') as retry:
            with self.assertRaisesRegex(RuntimeError,'versions differ'):r.repair(self.b)
        retry.assert_not_called();self.assertTrue((self.b/'ERROR.json').exists())

    def test_finished_repair_does_not_reinstall_or_resubmit(self):
        r.atomic(self.state/'CONTINUED.json',dict(job='123'))
        with patch.object(r,'verify_manifest'),patch.object(r,'runtime',return_value=self.mb), \
             patch.object(self.mb,'lock',side_effect=lambda p:contextlib.nullcontext()), \
             patch.object(r,'install_environment') as install,patch.object(r,'run_retries') as retry:
            r.repair(self.b)
        install.assert_not_called();retry.assert_not_called()

    def test_new_error_never_cleared(self):
        plan=self.plan();r.atomic(self.b/'ERROR.json',dict(error='new failure'))
        with self.retry_mocks([]):
            with self.assertRaisesRegex(RuntimeError,'Different workflow error'):r.continue_em(self.b,self.state,plan,self.mb)
        self.assertTrue((self.b/'ERROR.json').exists());self.assertFalse(self.submitted)

    def test_ambiguous_controller_not_resubmitted(self):
        plan=self.plan();r.atomic(self.b/'pending_submission.json',dict(kind='controller'))
        with self.retry_mocks([]):
            with self.assertRaisesRegex(RuntimeError,'Uncertain submission'):r.continue_em(self.b,self.state,plan,self.mb)
        self.assertFalse(self.submitted);self.assertTrue((self.b/'ERROR.json').exists())

    def test_accounting_uses_array_job_ids_and_waits_for_complete_records(self):
        task=dict(genes=['NPS','G000']);tasks=[(self.old,task,dict(job='100'))]
        with patch.object(self.mb,'queue_output',return_value='100_1|FAILED|1:0\n100_2|COMPLETED|0:0\n') as query:
            self.assertTrue(r.all_terminal(tasks,self.mb))
        self.assertIn('--format=JobID%40,State%40,ExitCode',query.call_args[0][0])
        with patch.object(self.mb,'queue_output',return_value='100_1|FAILED|1:0\n'):
            self.assertFalse(r.all_terminal(tasks,self.mb))

    def test_environment_is_private_and_does_not_grow_on_reentry(self):
        with patch.dict(os.environ,{},clear=False):
            r.configure_environment(self.b);first=dict(R_LIBS=os.environ['R_LIBS'],R_LIBS_USER=os.environ['R_LIBS_USER'])
            r.configure_environment(self.b)
            self.assertEqual(first,{k:os.environ[k] for k in first})
            self.assertTrue(first['R_LIBS_USER'].startswith(str(self.b/'r_library')))

    def test_runtime_remains_byte_identical(self):
        r.verify_manifest(self.b/'code',HERE/'baseline_SHA256SUMS')

    def test_python36(self):ast.parse((HERE/'repair.py').read_text(),feature_version=(3,6))


if __name__=='__main__':unittest.main()

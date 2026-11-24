import ast, contextlib, hashlib, importlib.util, io, os, shutil, subprocess, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import patch
HERE=Path(__file__).resolve().parents[1];ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE))
import upgrade
s=upgrade.support

def manifest(p):
    files=sorted(f for f in p.rglob('*') if f.is_file() and f!=p/'SHA256SUMS' and '__pycache__' not in f.parts)
    (p/'SHA256SUMS').write_bytes(''.join(s.digest(f)+'  '+f.relative_to(p).as_posix()+'\n' for f in files).encode())

class UpgradeTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='transition_rho08_',dir=str(ROOT/'tmp'))
        self.root=Path(self.temp.name).resolve();self.project=self.root/'project'
        self.branch=self.project/'workflows/slider_online_015_025';self.branch.mkdir(parents=True)
        self.bundle=self.root/'bundle';self.bundle.mkdir()
        shutil.copytree(HERE/'runtime',self.bundle/'runtime',ignore=shutil.ignore_patterns('__pycache__'));manifest(self.bundle/'runtime')
        shutil.copyfile(HERE/'baseline_SHA256SUMS',self.bundle/'baseline_SHA256SUMS');manifest(self.bundle)
        shutil.copytree(ROOT/'output/slider_online_taper_025_030_2026-11-10/runtime',self.branch/'code',ignore=shutil.ignore_patterns('__pycache__'))
        schedule=upgrade.replan.baseline_schedule()
        cfg=dict(source=str(self.project),source_iteration=14,rho=.8,passes=11,batches=61,full_steps=5,
            iteration_schedule=schedule,
            online_schedule=[dict(iteration=r['iteration'],batches=r['batches'],rho=r['rho']) for r in schedule if r['phase']=='minibatch'],
            schedule_change=dict(tag='taper_025_030_2026-11-10',start_iteration=26),
            runtime_order_file='plan/extend_024_038_2026-11-09/runtime_estimates.csv',
            workers=298,id='abc123',seed=20261104,bundle_sha256=s.digest(HERE/'baseline_SHA256SUMS'))
        s.atomic(self.branch/'config.json',cfg)
        for name in ('state.rds','model.rds','prior_history.csv','latest_priors.csv','original_prior_history.csv'):
            (self.branch/name).write_bytes(('protected '+name).encode())
        (self.branch/'progress.csv').write_text('stage\n196\n')
        self.genes=['G%05d'%i for i in range(18263)]
        s.HERE=self.bundle;self.mb=s.runtime()
        plan=[]
        for setting in schedule:
            i=setting['iteration'];group='../../results_slide_prior_em/iteration_%03d'%i
            batches=self.mb.balanced(self.genes,setting['batches'],cfg['seed']+i-14)
            for batch,genes in enumerate(batches,1):
                path='plan/extend_024_038_2026-11-09/iteration_%03d_batch_%02d.txt'%(i,batch)
                if i >= 29: path='plan/taper_025_030_2026-11-10/iteration_%03d_full.txt'%i
                s.write(self.branch/path,('\n'.join(genes)+'\n').encode())
                suffix='/batches/batch_%02d'%batch if setting['phase']=='minibatch' else '/batches/full_step'
                plan.append(dict(stage=len(plan)+1,iteration=i,phase=setting['phase'],batch=batch,rho=setting['rho'],
                    **{'pass':setting['pass_index']},group=group,results_dir=group+'/results',directory=group+suffix,genes_file=path))
        for i in (29,30):
            for batch,genes in enumerate(self.mb.balanced(self.genes,61,cfg['seed']+i-14),1):
                path='plan/extend_024_038_2026-11-09/iteration_%03d_batch_%02d.txt'%(i,batch)
                s.write(self.branch/path,('\n'.join(genes)+'\n').encode())
        self.mb.writecsv(self.branch/'stages.csv',plan)
        self.mb.writecsv(self.branch/cfg['runtime_order_file'],[dict(gene=g,seconds=1) for g in self.genes])
        results=self.project/'results_slide_prior_em';results.mkdir()
        for name in ('prior_history.csv','prior_history_long.csv','online_latest_priors.csv','iteration_summary.csv'):
            (results/name).write_text('history')
        for iteration in range(15,26):self.mb.assert_owned_iteration(self.branch,iteration)
        fit=results/'iteration_024/results/G.rds';fit.parent.mkdir(parents=True);fit.write_bytes(b'completed fit');self.fit=fit
        frozen={n:s.digest(self.branch/n) for n in ('config.json','model.rds','stages.csv',cfg['runtime_order_file'])}
        frozen.update({p.relative_to(self.branch).as_posix():s.digest(p) for p in (self.branch/'plan').rglob('*.txt')})
        s.atomic(self.branch/'frozen_inputs.json',frozen)
        s.HERE=self.bundle;self.mb=s.runtime();self.state=upgrade.state_dir(self.branch);self.state.mkdir(parents=True)
        self.priority='100';self.workers=True;self.events=[]
        s.atomic(self.bundle/'launch.json',dict(gate='501',watchdog='502'))
    def tearDown(self):
        assert (ROOT/'tmp').resolve() in self.root.parents
        self.temp.cleanup()
    def queue(self):
        rows=[dict(job='101',array='101',name='slide_online_c_abc123',state='PENDING')]
        if self.workers:rows+=[dict(job='100_1',array='100',name='slide_online_f_abc123',state='RUNNING')]
        return rows
    def details(self,job):
        if job=='502':
            return dict(JobName='slide_rho08_recover',UserId='test(1)',WorkDir=str(self.bundle),Command=str(self.bundle/'recover_job'),Dependency='afterany:501(unfulfilled)')
        self.assertEqual(job,'101')
        return dict(JobName='slide_online_c_abc123',UserId='test(1)',WorkDir=str(self.branch),
                    Command=str(self.branch/'code/controller_job'),JobState='PENDING',Priority=self.priority)
    def action(self,action,job):
        cmd=['scontrol',action,job]
        self.events.append(cmd)
        self.assertEqual(cmd[0],'scontrol')
        if cmd==['scontrol','hold','101']:self.priority='0'
        elif cmd==['scontrol','release','101']:self.priority='100'
        else:self.fail('Unexpected action: '+str(cmd))
    @contextlib.contextmanager
    def mocks(self):
        with patch.object(upgrade,'HERE',self.bundle),patch.object(upgrade,'runtime',return_value=self.mb), \
             patch.dict(os.environ,USER='test',SLURM_JOB_ID='501'), \
             patch.object(self.mb,'lock',side_effect=lambda p:contextlib.nullcontext()), \
             patch.object(self.mb,'queue',side_effect=self.queue),patch.object(upgrade,'details',side_effect=self.details), \
             patch.object(upgrade,'control_action',side_effect=self.action), \
             patch.object(upgrade,'inspect_checkpoint',side_effect=self.inspect), \
             patch.object(upgrade.cleanup_first,'ensure'), \
             patch.object(upgrade.time,'sleep',side_effect=lambda n:setattr(self,'workers',False)):
            yield
    def inspect(self,branch,state):
        (state/'checkpoint.csv').write_text('stage,genes\n196,18263\n')
        (state/'cohort.txt').write_text('\n'.join(self.genes)+'\n')
    def held(self):
        self.priority='0';self.workers=False;s.atomic(self.state/'hold.json',dict(job='101',original_priority='100'))
    def test_live_gate_drains_preserves_and_releases(self):
        before=upgrade.protected(self.branch,self.mb);fit=s.digest(self.fit)
        with self.mocks():upgrade.gate(self.branch)
        self.assertEqual(self.events,[['scontrol','hold','101'],['scontrol','release','101']])
        after=upgrade.protected(self.branch,self.mb);self.assertTrue(all(after[k]==v for k,v in before.items()));self.assertEqual(fit,s.digest(self.fit))
        self.mb.verify_code(self.branch/'code');self.mb.verify_inputs(self.branch)
        self.assertTrue((self.state/'INSTALLED.json').exists())
    def test_no_install_while_workers_active(self):
        self.held();self.workers=True;before=(self.branch/'code/SHA256SUMS').read_bytes()
        with self.mocks():
            with self.assertRaisesRegex(RuntimeError,'still active'):upgrade.install(self.branch,self.mb)
        self.assertEqual(before,(self.branch/'code/SHA256SUMS').read_bytes())
    def test_previous_patch_watchdog_finishes_before_new_hold(self):
        waited=[False];original=self.queue
        def queue():
            rows=original()
            if not waited[0]:rows.append(dict(job='99',array='99',name='slide_extend_recover',state='PENDING'))
            return rows
        def sleep(seconds):
            if not waited[0]:
                self.assertFalse(self.events);waited[0]=True
            self.workers=False
        with self.mocks(),patch.object(self.mb,'queue',side_effect=queue),patch.object(upgrade.time,'sleep',side_effect=sleep):
            upgrade.gate(self.branch)
        self.assertTrue(waited[0]);self.assertEqual(self.priority,'100')
    def test_recovery_releases_hold_without_install_plan(self):
        self.held();self.workers=True;before=(self.branch/'code/SHA256SUMS').read_bytes()
        with self.mocks():upgrade.recover(self.branch,self.mb)
        self.assertEqual(self.priority,'100');self.assertEqual(before,(self.branch/'code/SHA256SUMS').read_bytes())
    def test_watchdog_finishes_interrupted_code_swap(self):
        self.held();original=s.move
        def interrupt(src,dst,root):
            original(src,dst,root)
            if Path(src)==self.branch/'code':raise OSError('node lost after code backup')
        with self.mocks(),patch.object(s,'move',side_effect=interrupt):
            with self.assertRaisesRegex(OSError,'node lost'):upgrade.install(self.branch,self.mb)
        self.assertFalse((self.branch/'code').exists())
        with self.mocks():upgrade.recover(self.branch,self.mb)
        self.mb.verify_code(self.branch/'code');self.mb.verify_inputs(self.branch);self.assertEqual(self.priority,'100')
    def test_watchdog_finishes_interrupted_configuration_update(self):
        self.held();original=upgrade.write
        def interrupt(path,data):
            original(path,data)
            if Path(path)==self.branch/'config.json':raise OSError('node lost after config write')
        with self.mocks(),patch.object(upgrade,'write',side_effect=interrupt):
            with self.assertRaisesRegex(OSError,'node lost'):upgrade.install(self.branch,self.mb)
        with self.mocks():upgrade.recover(self.branch,self.mb)
        self.mb.verify_code(self.branch/'code');self.mb.verify_inputs(self.branch);self.assertEqual(self.priority,'100')
    def test_install_failure_before_plan_restores_continuation(self):
        with self.mocks(),patch.object(upgrade,'protected',side_effect=RuntimeError('snapshot failed')):
            with self.assertRaisesRegex(RuntimeError,'snapshot failed'):upgrade.gate(self.branch)
        self.assertEqual(self.priority,'100');self.assertFalse((self.state/'PLAN.json').exists())
    def test_existing_error_is_never_cleared(self):
        s.atomic(self.branch/'ERROR.json',dict(error='another failure'))
        with self.mocks():
            with self.assertRaisesRegex(RuntimeError,'Existing workflow failure'):upgrade.gate(self.branch)
        self.assertFalse(self.events);self.assertTrue((self.branch/'ERROR.json').exists())
    def test_wrong_controller_identity_not_held(self):
        original=self.details
        def wrong(job):
            d=original(job)
            if job=='101':d['WorkDir']='/unrelated/project'
            return d
        with self.mocks(),patch.object(upgrade,'details',side_effect=wrong):
            with self.assertRaisesRegex(RuntimeError,'identity'):upgrade.gate(self.branch)
        self.assertFalse(self.events)
    def test_user_held_controller_not_released(self):
        self.priority='0'
        with self.mocks():
            with self.assertRaisesRegex(RuntimeError,'already held'):upgrade.gate(self.branch)
        self.assertFalse(self.events);self.assertEqual(self.priority,'0')
    def test_no_confirmed_watchdog_no_hold(self):
        s.atomic(self.bundle/'launch.json',dict(gate='501'))
        with self.mocks():
            with self.assertRaisesRegex(RuntimeError,'No confirmed recovery'):upgrade.gate(self.branch)
        self.assertFalse(self.events)
    def test_changed_analysis_blocks_install(self):
        self.held()
        with self.mocks():upgrade.install(self.branch,self.mb)
        (self.branch/'state.rds').write_text('changed checkpoint')
        with self.mocks():
            with self.assertRaisesRegex(RuntimeError,'Analysis changed'):upgrade.install(self.branch,self.mb)
    def test_repeat_completed_upgrade_only_releases(self):
        with self.mocks():upgrade.gate(self.branch)
        before=s.digest(self.branch/'state.rds')
        with self.mocks(),patch.object(upgrade,'install') as install:
            upgrade.gate(self.branch);install.assert_not_called()
        self.assertEqual(before,s.digest(self.branch/'state.rds'))
    def test_launch_orders_held_gate_watchdog_then_release(self):
        (self.bundle/'launch.json').unlink();self.workers=False
        calls=[]
        def output(cmd,**kw):calls.append(cmd);return '501' if len(calls)==1 else '502'
        with self.mocks(),patch.object(upgrade.subprocess,'check_output',side_effect=output), \
             patch.object(upgrade,'control_action') as action:
            upgrade.launch()
        self.assertIn('--hold',calls[0]);self.assertIn('--dependency=afterany:501',calls[1])
        action.assert_called_once_with('release','501')
    def test_release_timeout_checks_state_before_another_action(self):
        self.held();calls=[]
        def accepted(action,job):
            self.action(action,job);calls.append((action,job))
            raise subprocess.TimeoutExpired(['scontrol',action,job],60)
        with self.mocks(),patch.object(upgrade,'control_action',side_effect=accepted):
            upgrade.release(self.branch,self.mb)
        self.assertEqual(calls,[('release','101')]);self.assertEqual(self.priority,'100')
    def test_release_transient_failure_retries_while_still_held(self):
        self.held();calls=[]
        def retry(action,job):
            calls.append((action,job))
            if len(calls)==1:raise subprocess.CalledProcessError(1,['scontrol',action,job],stderr='Socket timed out on send/recv operation')
            self.action(action,job)
        with self.mocks(),patch.object(upgrade,'control_action',side_effect=retry):
            upgrade.release(self.branch,self.mb)
        self.assertEqual(len(calls),2);self.assertEqual(self.priority,'100')
    def test_scontrol_read_timeout_is_retried(self):
        raw='JobName=fixture JobState=PENDING Priority=0'
        with patch.object(upgrade,'runtime',return_value=self.mb),patch.dict(os.environ,SLURM_JOB_ID='501'), \
             patch.object(self.mb.subprocess,'check_output',side_effect=[subprocess.TimeoutExpired(['scontrol'],60),raw]), \
             patch.object(self.mb.time,'sleep'),contextlib.redirect_stderr(io.StringIO()):
            self.assertEqual(upgrade.details('101')['Priority'],'0')




    def test_watchdog_finishes_interrupted_stage_plan_update(self):
        self.held();original=upgrade.write
        def interrupt(path,data):
            original(path,data)
            if Path(path)==self.branch/'stages.csv':raise OSError('node lost after stages write')
        with self.mocks(),patch.object(upgrade,'write',side_effect=interrupt):
            with self.assertRaisesRegex(OSError,'node lost'):upgrade.install(self.branch,self.mb)
        with self.mocks():upgrade.recover(self.branch,self.mb)
        self.mb.verify_inputs(self.branch);self.assertEqual(len(self.mb.csvrows(self.branch/'stages.csv')),520)
        self.assertEqual(self.priority,'100')

    def test_unknown_owner_or_changed_cohort_refused(self):
        self.inspect(self.branch,self.state)
        (self.state/'cohort.txt').write_text('\n'.join(self.genes[:-1]+['UNKNOWN'])+'\n')
        with self.assertRaisesRegex(RuntimeError,'cohort differs'):upgrade.replan.prepare(self.branch,self.mb,self.state)
        self.inspect(self.branch,self.state)
        s.atomic(self.project/'results_slide_prior_em/iteration_016/ONLINE_OWNER.json',dict(workflow_id='foreign'))
        with self.assertRaisesRegex(RuntimeError,'ownership'):upgrade.replan.prepare(self.branch,self.mb,self.state)

    def test_resume_uses_upgraded_settings_and_never_rebuilds_plan(self):
        # Match a real launch identity, then install and resume from that code.
        import types
        cfg=s.read(self.branch/'config.json')
        cfg.update(schema=3,branch=str(self.branch),poll_minutes=1,
                   id=hashlib.sha256(str(self.branch).encode()).hexdigest()[:6])
        # Runtime job identity is mocked only for this scheduler-free resume test.
        s.atomic(self.branch/'config.json',cfg)
        frozen=s.read(self.branch/'frozen_inputs.json');frozen['config.json']=s.digest(self.branch/'config.json')
        s.atomic(self.branch/'frozen_inputs.json',frozen)
        for iteration in range(15,26):
            s.atomic(self.project/('results_slide_prior_em/iteration_%03d/ONLINE_OWNER.json'%iteration),dict(workflow_id=cfg['id']))
        self.inspect(self.branch,self.state)
        upgraded,stages,files,summary=upgrade.replan.prepare(self.branch,self.mb,self.state)
        upgraded['bundle_sha256']=s.digest(self.branch/'code/SHA256SUMS')
        s.atomic(self.branch/'config.json',upgraded);s.atomic(self.branch/'HANDOFF.json',dict(done=True))
        before=s.digest(self.branch/'stages.csv')
        args=types.SimpleNamespace(source=str(self.project),branch=str(self.branch),workers=298,resume=True,handoff=False)
        with self.mocks(),patch.object(self.mb,'__file__',str(self.branch/'code/minibatch.py')), \
             patch.object(self.mb,'verify_code'),patch.object(self.mb,'queue',return_value=[]), \
             patch.object(self.mb,'submission_queue',return_value=[]),patch.object(self.mb,'submit') as submit, \
             patch.object(self.mb,'make_plan') as make:
            self.mb.launch(args);submit.assert_called_once();make.assert_not_called()
        self.assertEqual(s.digest(self.branch/'stages.csv'),before)

    def test_missing_original_online_plan_refused(self):
        self.inspect(self.branch,self.state)
        (self.branch/'plan/extend_024_038_2026-11-09/iteration_029_batch_01.txt').unlink()
        with self.assertRaisesRegex(RuntimeError,'Missing/changed original'):
            upgrade.replan.prepare(self.branch,self.mb,self.state)

    def test_controller_stops_at_520_not_400(self):
        with self.mocks():upgrade.gate(self.branch)
        for progress in (518,519,520):
            (self.branch/'progress.csv').write_text('stage\n%d\n'%progress)
            row=self.mb.csvrows(self.branch/'stages.csv')[min(progress,519)]
            commands=[]
            def run(branch,mode,*args):
                commands.append(mode)
                if mode=='commit':(self.branch/'progress.csv').write_text('stage\n520\n')
            with self.mocks(),contextlib.ExitStack() as stack:
                for name,value in [('verify_code',None),('submission_queue',[]),('submit','999'),
                                   ('finish_source',True),('seed_run',True),('queue',[]),
                                   ('retire',None),('assert_owned_iteration',None),
                                   ('active_assignments',({}, {}, 0)),('is_done',True)]:
                    stack.enter_context(patch.object(self.mb,name,return_value=value))
                stack.enter_context(patch.object(self.mb,'rrun',side_effect=run))
                self.mb.control_once(self.branch)
            if progress==518:
                self.assertFalse((self.branch/'DONE.json').exists());self.assertIn('prepare',commands)
            else:
                self.assertEqual(s.read(self.branch/'DONE.json')['stages'],520)
                self.assertEqual(s.read(self.branch/'DONE.json')['final_iteration'],30)
                (self.branch/'DONE.json').unlink()





    def test_idle_upgrade_submits_once_and_watchdog_does_not_duplicate(self):
        self.workers=False
        with self.mocks(),patch.object(self.mb,'queue',return_value=[]), \
             patch.object(self.mb,'submission_queue',return_value=[]),patch.object(self.mb,'submit',return_value='777') as submit:
            upgrade.gate(self.branch);upgrade.recover(self.branch,self.mb)
        submit.assert_called_once();self.assertFalse(self.events)
        self.assertTrue((self.state/'INSTALLED.json').exists())
        self.assertEqual(s.read(self.state/'CONTINUED.json')['job'],'777')





    def test_exact_schedule_cohort_old_assignments_and_runtime_order(self):
        import csv
        old=self.mb.csvrows(self.branch/'stages.csv');self.inspect(self.branch,self.state)
        before_runtime=(self.branch/s.read(self.branch/'config.json')['runtime_order_file']).read_bytes()
        cfg,data,files,summary=upgrade.replan.prepare(self.branch,self.mb,self.state)
        new=list(csv.DictReader(io.StringIO(data.decode())))
        self.assertEqual(new[:215],old[:215]);self.assertEqual(len(new),520)
        self.assertEqual((cfg['passes'],cfg['full_steps']),(13,3))
        for i,rho in ((25,.8),(26,.8),(27,.8),(28,.8),(29,.8),(30,.8)):
            rows=[r for r in new if int(r['iteration'])==i]
            self.assertEqual(len(rows),61)
            self.assertEqual({float(r['rho']) for r in rows},{rho})
            members=[]
            for row in rows:
                path=row['genes_file']
                members+=(files[path] if path in files else (self.branch/path).read_bytes()).decode().splitlines()
            self.assertEqual(len(members),18263);self.assertEqual(set(members),set(self.genes))
            if i<=28:
                previous=[r for r in old if int(r['iteration'])==i]
                for a,b in zip(previous,rows):
                    self.assertEqual({k:v for k,v in a.items() if k!='rho'},{k:v for k,v in b.items() if k!='rho'})
        self.assertEqual(files,{})
        self.assertEqual(before_runtime,(self.branch/cfg['runtime_order_file']).read_bytes())
        self.assertEqual(summary['final_iteration'],30)

    def test_025_may_start_or_complete_because_it_is_unchanged(self):
        self.mb.assert_owned_iteration(self.branch,25);self.inspect(self.branch,self.state)
        for stage in (196,197,215):
            (self.state/'checkpoint.csv').write_text('stage,genes\n%d,18263\n'%stage)
            (self.branch/'progress.csv').write_text('stage\n%d\n'%stage)
            _,_,_,summary=upgrade.replan.prepare(self.branch,self.mb,self.state)
            self.assertEqual(summary['preserved_plan_stages'],215)

    def test_026_directory_or_task_refused(self):
        self.inspect(self.branch,self.state);self.mb.assert_owned_iteration(self.branch,26)
        with self.assertRaisesRegex(RuntimeError,'already exists'):upgrade.replan.prepare(self.branch,self.mb,self.state)
        d=self.project/'results_slide_prior_em/iteration_026';(d/'ONLINE_OWNER.json').unlink();d.rmdir()
        s.atomic(self.branch/'tasks/task_009999/task.json',dict(stage=216))
        with self.assertRaisesRegex(RuntimeError,'task for 026'):upgrade.replan.prepare(self.branch,self.mb,self.state)

    def test_pending_submission_can_drain_but_must_be_resolved_before_install(self):
        s.atomic(self.branch/'pending_submission.json',dict(kind='workers'))
        with self.mocks():
            upgrade.validate_baseline(self.branch,self.mb,allow_pending=True)
            with self.assertRaisesRegex(RuntimeError,'Unresolved submission'):upgrade.validate_baseline(self.branch,self.mb)

    def test_scientific_and_scheduler_runtime_identical_to_baseline(self):
        baseline=ROOT/'output/slider_online_taper_025_030_2026-11-10/runtime'
        for p in baseline.rglob('*'):
            if p.is_file() and '__pycache__' not in p.parts and p.name not in ('SHA256SUMS','README.md'):
                self.assertEqual(p.read_bytes(),(HERE/'runtime'/p.relative_to(baseline)).read_bytes(),str(p))

    def test_python36(self):
        for name in ('upgrade.py','support.py','replan.py','cleanup_first.py','build_bundle.py'):
            ast.parse((HERE/name).read_text(),feature_version=(3,6))

    def test_cleanup_failure_leaves_idle_workflow_unsubmitted(self):
        self.workers=False
        with self.mocks(),patch.object(self.mb,'queue',return_value=[]), \
             patch.object(upgrade.cleanup_first,'ensure',side_effect=RuntimeError('cleanup failed')), \
             patch.object(self.mb,'submit') as submit:
            with self.assertRaisesRegex(RuntimeError,'cleanup failed'):upgrade.gate(self.branch)
            submit.assert_not_called()
        self.assertFalse((self.state/'PLAN.json').exists())
        self.assertFalse((self.state/'INSTALLED.json').exists())

    def test_invalid_future_plan_blocks_before_cleanup(self):
        (self.branch/'plan/extend_024_038_2026-11-09/iteration_029_batch_01.txt').unlink()
        with self.mocks(),patch.object(upgrade.cleanup_first,'ensure') as cleanup:
            with self.assertRaises(Exception):upgrade.gate(self.branch)
            cleanup.assert_not_called()

if __name__=='__main__':unittest.main()

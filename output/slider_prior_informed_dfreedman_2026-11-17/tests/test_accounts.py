import ast, contextlib, copy, importlib.util, io, json, os, shutil, subprocess, sys, tempfile, unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

BUNDLE=Path(os.environ.get('DFREEDMAN_BUNDLE','output/slider_prior_informed_dfreedman_2026-11-17')).resolve()
BASE=BUNDLE.parent/'slider_prior_informed_online_zero_v2_2026-11-17/runtime'
PREVIOUS=BUNDLE.parent/'slider_prior_informed_memory24_2026-11-17'
sys.path.insert(0,str(BUNDLE))
import support as s
import install as installer
import control
import status

@contextlib.contextmanager
def unlocked(path):yield

class AccountTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='informed-dfreedman-')
        self.project=Path(self.temp.name).resolve()
        self.branch=self.project/'workflows/slider_prior_informed_em';self.branch.mkdir(parents=True)
        shutil.copytree(BASE,self.branch/'code')
        self.previous=self.branch/'resource_controls'/s.PREVIOUS_TAG
        shutil.copytree(PREVIOUS,self.previous)
        self.cfg=dict(source=str(self.project),branch=str(self.branch),mode='online_from_zero',rho=.8,
          batch_size=300,passes=10,poll_seconds=60,workers=298,id='test123',bundle_sha256=s.sha(BASE/'SHA256SUMS'))
        (self.branch/'config.json').write_text(json.dumps(self.cfg))
        (self.branch/'INITIALIZED.json').write_text('{}')
        for name in ('model.rds','state.rds','stages.csv','initial_priors.csv'):
            (self.branch/name).write_bytes(('preserved '+name).encode())
        (self.branch/'progress.csv').write_text('stage\n0\n')
        (self.branch/'frozen_inputs.json').write_text(json.dumps({
          name:s.sha(self.branch/name) for name in ('config.json','model.rds','stages.csv')}))
        self.results=self.project/'results_slide_prior_informed_em/iteration_000/results'
        self.results.mkdir(parents=True);(self.results/'FINISHED.rds').write_bytes(b'completed gene fit')
        self.receipts=self.results.parent/'batches/batch_001/receipts';self.receipts.mkdir(parents=True)
        (self.receipts/'FINISHED.json').write_text('{"gene":"FINISHED","stage":1}')
        self.mb=s.load_runtime(self.branch)
        self.controller,self.worker=self.mb.names(self.cfg)
        self.task=self.register('200',['G1','G2','G3','G4','G5'])
        self.register('199',['RETRY']);self.register('201',['RETRY'])
        self.rows=[self.row('200_1','RUNNING','None','24G'),self.row('200_2','RUNNING','None','48G'),
          self.row('200_3','PENDING','Resources','24G'),self.row('200_4','PENDING','JobHeldUser','24G'),
          self.row('200_5','PENDING','JobHeldAdmin','24G'),self.row('201_1','PENDING','Resources','48G'),
          dict(job='9',array='9',name='slide_online_c_other',state='PENDING',reason='JobHeldUser',
               memory='16G',account='pi-mstephens',start='N/A'),
          dict(job='10',array='10',name='unrelated_analysis',state='RUNNING',reason='None',
               memory='8G',account='pi-dfreedman',start='N/A')]
        self.rows += [self.controller_row('100','RUNNING','None'),self.controller_row('101','PENDING','Dependency')]
        self.mb.atomic(self.branch/'last_controller.json',dict(job='101',command=[
          '--dependency=afterany:100',str(self.previous/'controller_job'),str(self.branch),str(self.previous)]))
        self.mb.atomic(self.branch/'heartbeat.json',dict(job='100'))
        self.commands=[];self.next_job=300;self.fail_preflight=False;self.on_preflight=None

    def tearDown(self):self.temp.cleanup()

    def register(self,job,genes,stage=1):
        td=self.branch/'tasks'/('task_'+job);td.mkdir(parents=True)
        task=dict(directory=str(td),stage=stage,genes=genes,stage_dir='preserved stage',input_sha256='input')
        self.mb.atomic(td/'task.json',task);self.mb.atomic(td/'submission.json',dict(job=job,task=task))
        return task

    def row(self,jid,state,reason,memory):
        return dict(job=jid,array=jid.split('_')[0],name=self.worker,state=state,reason=reason,
                    memory=memory,account='pi-mstephens',start='N/A')

    def controller_row(self,jid,state,reason,account='pi-mstephens'):
        return dict(job=jid,array=jid,name=self.controller,state=state,reason=reason,
                    memory='16G',account=account,start='N/A')

    def get_queue(self):return copy.deepcopy(self.rows)

    def other_jobs(self):return [r for r in self.get_queue() if r['name']!=self.controller]

    def protected(self):
        paths=list((self.branch/'code').rglob('*'))+list(self.previous.rglob('*'))
        paths+=list((self.project/'results_slide_prior_informed_em').rglob('*'))
        paths+=list((self.branch/'tasks').rglob('*'))
        paths+=[self.branch/n for n in ('config.json','frozen_inputs.json','model.rds','state.rds',
                 'stages.csv','progress.csv','initial_priors.csv')]
        return {str(p):s.sha(p) for p in paths if p.is_file()}

    def run_command(self,cmd,**kwargs):
        self.commands.append(cmd)
        if cmd[0]=='sbatch':
            self.assertIn('--test-only',cmd);self.assertIn('--account=pi-dfreedman',cmd)
            self.assertIn('--mem=16384',cmd)
            if self.on_preflight:self.on_preflight()
            return SimpleNamespace(returncode=int(self.fail_preflight),stdout='dry run only',
              stderr='Invalid account or account/partition combination specified' if self.fail_preflight else '')
        if cmd[0]=='scancel':
            current={r['job']:r for r in self.rows}
            self.assertTrue(all(current[j]['name']==self.controller for j in cmd[1:]))
            self.rows=[r for r in self.rows if r['job'] not in cmd[1:]]
            return SimpleNamespace(returncode=0,stdout='',stderr='')
        raise AssertionError('Unexpected scheduler mutation: '+repr(cmd))

    def fake_sbatch(self,cmd,**kwargs):
        self.assertEqual(cmd[0],'sbatch');self.assertNotIn('--test-only',cmd)
        self.assertIn('--account=pi-dfreedman',cmd);self.commands.append(cmd)
        job=str(self.next_job);self.next_job+=1
        self.rows.append(self.controller_row(job,'PENDING','BeginTime','pi-dfreedman'))
        return job+'\n'

    @contextlib.contextmanager
    def mocks(self):
        with patch.object(s,'load_runtime',return_value=self.mb),patch.object(self.mb,'lock',side_effect=unlocked),\
             patch.object(s,'queue',side_effect=lambda mb:self.get_queue()),patch.object(self.mb,'queue',side_effect=self.get_queue),\
             patch.object(s.subprocess,'run',side_effect=self.run_command),\
             patch.object(self.mb.subprocess,'check_output',side_effect=self.fake_sbatch):
            yield

    def test_full_upgrade_preserves_progress_results_and_all_existing_workers(self):
        before=self.protected();other=self.other_jobs()
        with self.mocks():installer.install(self.branch)
        self.assertEqual(before,self.protected());self.assertEqual(other,self.other_jobs())
        self.assertIn('--test-only',self.commands[0])
        self.assertEqual([c for c in self.commands if c[0]=='scancel'],[['scancel','101'],['scancel','100']])
        self.assertFalse(any(c[0]=='scontrol' for c in self.commands))
        active=self.mb.read(self.branch/'repairs'/s.TAG/'ACTIVE.json')
        self.assertEqual(active['account'],'pi-dfreedman');self.assertEqual(active['existing_worker_jobs_changed'],0)
        self.assertEqual((active['first_attempt_mib'],active['retry_mib']),(24576,49152))
        self.assertEqual(self.rows[-1]['account'],'pi-dfreedman')

    def test_repeat_is_noop_when_new_controller_queued(self):
        with self.mocks():
            installer.install(self.branch);count=len(self.commands);installer.install(self.branch)
        self.assertEqual(count,len(self.commands))

    def test_resume_after_controller_exit_keeps_account_policy(self):
        other=self.other_jobs()
        with self.mocks():
            installer.install(self.branch)
            self.rows=[r for r in self.rows if r['name']!=self.controller]
            installer.install(self.branch)
        submissions=[c for c in self.commands if c[0]=='sbatch' and '--test-only' not in c]
        self.assertEqual(len(submissions),2)
        self.assertTrue(all('--account=pi-dfreedman' in c for c in submissions))
        self.assertEqual(self.other_jobs(),other)

    def test_account_preflight_failure_leaves_old_controllers_running(self):
        before=self.get_queue();self.fail_preflight=True
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'preflight failed'):
            installer.install(self.branch)
        self.assertEqual(before,self.get_queue());self.assertEqual(len(self.commands),1)
        self.assertFalse((self.branch/'pending_submission.json').exists())

    def test_preflight_timeout_leaves_every_job_unchanged(self):
        before=self.get_queue()
        with self.mocks(),patch.object(s.subprocess,'run',side_effect=subprocess.TimeoutExpired('sbatch',120)),\
             self.assertRaises(subprocess.TimeoutExpired):installer.install(self.branch)
        self.assertEqual(before,self.get_queue())

    def test_previous_adapter_corruption_blocks_before_scheduler_calls(self):
        (self.previous/'support.py').write_text('modified predecessor')
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'Changed file'):installer.install(self.branch)
        self.assertFalse(self.commands)

    def test_previous_manifest_change_blocks_before_scheduler_calls(self):
        (self.previous/'SHA256SUMS').write_text('modified manifest')
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'manifest differs'):installer.install(self.branch)
        self.assertFalse(self.commands)

    def test_frozen_scientific_inputs_must_match(self):
        (self.branch/'model.rds').write_text('modified model')
        with self.assertRaises(RuntimeError):s.load_runtime(self.branch)

    def test_existing_error_or_ambiguous_submission_is_preserved(self):
        for name in ('ERROR.json','pending_submission.json'):
            marker=self.branch/name;self.mb.atomic(marker,dict(error='existing condition'))
            before=marker.read_bytes()
            with self.mocks(),self.assertRaisesRegex(RuntimeError,name):installer.install(self.branch)
            self.assertEqual(marker.read_bytes(),before);self.assertFalse(self.commands);marker.unlink()

    def test_finished_run_submits_nothing(self):
        self.mb.atomic(self.branch/'DONE.json',dict(stages=610))
        with self.mocks():installer.install(self.branch)
        self.assertFalse(self.commands)

    def test_held_controller_is_not_cancelled(self):
        self.rows[-1]['reason']='JobHeldUser';before=self.get_queue()
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'controller is held'):installer.install(self.branch)
        self.assertEqual(before,self.get_queue());self.assertFalse(any(c[0]=='scancel' for c in self.commands))

    def test_unregistered_controller_is_not_cancelled(self):
        self.rows.append(self.controller_row('999','RUNNING','None'));before=self.get_queue()
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'Unregistered controller'):installer.install(self.branch)
        self.assertEqual(before,self.get_queue());self.assertFalse(any(c[0]=='scancel' for c in self.commands))

    def test_unregistered_worker_blocks_before_preflight(self):
        self.rows.append(self.row('999_1','RUNNING','None','24G'))
        with self.mocks(),self.assertRaisesRegex(RuntimeError,'Unregistered worker'):installer.install(self.branch)
        self.assertFalse(self.commands)

    def new_task(self,name,genes,stage=1):
        td=self.branch/'tasks'/name;td.mkdir()
        return dict(self.task,directory=str(td),genes=genes,stage=stage)

    def test_first_attempt_account_and_memory_override_old_environment(self):
        s.adapt(self.mb,BUNDLE);task=self.new_task('new_first',['NEW'])
        with patch.dict(os.environ,{'SBATCH_ACCOUNT':'pi-mstephens','SBATCH_MEM_PER_NODE':'49152'}),\
             patch.object(self.mb.subprocess,'check_output',return_value='400\n') as submit:
            self.mb.submit(self.branch,'workers',[],task=task)
        cmd=submit.call_args.args[0]
        self.assertIn('--account=pi-dfreedman',cmd);self.assertIn('--mem=24576',cmd)
        self.assertEqual(sum(c.startswith('--account=') for c in cmd),1)
        self.assertIn(str(self.branch/'code/worker_job'),cmd)
        receipt=self.mb.read(Path(task['directory'])/'submission.json')
        self.assertEqual(receipt['requested_account'],'pi-dfreedman');self.assertEqual(receipt['requested_memory_mib'],24576)

    def test_retry_and_mixed_arrays_keep_48g_on_new_account(self):
        s.adapt(self.mb,BUNDLE)
        for index,genes in enumerate((['G1'],['G2','NEW'])):
            task=self.new_task('retry_'+str(index),genes)
            with patch.object(self.mb.subprocess,'check_output',return_value=str(401+index)+'\n') as submit:
                self.mb.submit(self.branch,'workers',[],task=task)
            cmd=submit.call_args.args[0]
            self.assertIn('--mem=49152',cmd);self.assertIn('--account=pi-dfreedman',cmd)

    def test_first_attempt_in_later_stage_uses_24g(self):
        self.assertEqual(s.task_memory(self.branch,dict(self.task,stage=2),mb=self.mb),24576)
        self.assertEqual(s.task_memory(self.branch,None,mb=self.mb),16384)

    def test_successor_preserves_account_dependency_and_adapter(self):
        adapter=self.branch/'resource_controls'/s.TAG;s.copy_adapter(adapter);s.adapt(self.mb,adapter)
        with patch.object(self.mb,'submission_queue',return_value=[]),\
             patch.object(self.mb.subprocess,'check_output',return_value='410\n') as submit:
            self.mb.ensure_controller_successor(self.branch,'409');self.mb.ensure_controller_successor(self.branch,'409')
        self.assertEqual(submit.call_count,1);cmd=submit.call_args.args[0]
        for arg in ('--account=pi-dfreedman','--mem=16384','--dependency=afterany:409',str(adapter/'controller_job')):
            self.assertIn(arg,cmd)
        self.assertEqual(cmd[-1],str(adapter))

    def test_ambiguous_controller_ack_is_never_replayed(self):
        s.adapt(self.mb,BUNDLE)
        with patch.object(self.mb.subprocess,'check_output',return_value='unrecognized') as submit:
            with self.assertRaisesRegex(RuntimeError,'Ambiguous sbatch response'):self.mb.submit(self.branch,'controller',[])
            with self.assertRaisesRegex(RuntimeError,'Ambiguous previous submission'):self.mb.submit(self.branch,'controller',[])
        self.assertEqual(submit.call_count,1);self.assertTrue((self.branch/'pending_submission.json').exists())

    def test_controller_confirms_actual_slurm_account(self):
        with patch.object(s,'load_runtime',return_value=self.mb),patch.object(sys,'argv',['control.py',str(self.branch)]),\
             patch.dict(os.environ,{'SLURM_JOB_ACCOUNT':'pi-dfreedman'}),patch.object(self.mb,'control') as run:
            control.main()
        run.assert_called_once_with(self.branch)

    def test_wrong_controller_account_stops_before_new_submissions(self):
        with patch.object(s,'load_runtime',return_value=self.mb),patch.object(sys,'argv',['control.py',str(self.branch)]),\
             patch.dict(os.environ,{'SLURM_JOB_ACCOUNT':'pi-mstephens'}),patch.object(self.mb,'control') as run:
            with self.assertRaisesRegex(RuntimeError,'Controller account differs'):control.main()
        run.assert_not_called();self.assertTrue((self.branch/'ERROR.json').exists())

    def test_status_reports_mixed_accounts_and_unchanged_worker_memory(self):
        with self.mocks():installer.install(self.branch)
        buf=io.StringIO()
        with self.mocks(),patch.object(self.mb,'status'),patch.object(sys,'argv',['status.py','--branch',str(self.branch)]),\
             contextlib.redirect_stdout(buf):status.main()
        output=buf.getvalue()
        self.assertIn('Future submissions: pi-dfreedman',output)
        self.assertIn('pi-mstephens | RUNNING | 24G',output);self.assertIn('pi-mstephens | RUNNING | 48G',output)
        self.assertIn('pi-dfreedman | PENDING | 16G',output)

    def test_controller_lock_is_taken_after_old_controllers_stop(self):
        @contextlib.contextmanager
        def check_lock(path):
            if path.name=='.controller.lock':self.assertFalse(any(r['name']==self.controller for r in self.rows))
            yield
        with self.mocks(),patch.object(self.mb,'lock',side_effect=check_lock):installer.install(self.branch)

    def test_progress_advanced_during_preflight_is_preserved(self):
        def advance():
            (self.branch/'progress.csv').write_text('stage\n1\n')
            (self.branch/'state.rds').write_bytes(b'newly committed state')
            (self.results/'JUST_FINISHED.rds').write_bytes(b'new completed result')
        self.on_preflight=advance
        with self.mocks():installer.install(self.branch)
        self.assertEqual((self.branch/'progress.csv').read_text(),'stage\n1\n')
        self.assertEqual((self.branch/'state.rds').read_bytes(),b'newly committed state')
        self.assertEqual((self.results/'JUST_FINISHED.rds').read_bytes(),b'new completed result')

    def test_bundle_syntax_manifest_and_submission_diff(self):
        for p in BUNDLE.glob('*.py'):ast.parse(p.read_text(),feature_version=(3,6))
        s.verify_self()
        new=(BUNDLE/'resource_submit.py').read_text()
        restored=new.replace("'--account='+RESOURCE_ACCOUNT,",'').replace(',requested_account=RESOURCE_ACCOUNT','')
        self.assertEqual(restored,(PREVIOUS/'resource_submit.py').read_text())
        self.assertFalse(hasattr(s,'tune_pending'));self.assertFalse(hasattr(s,'release_journal'))

if __name__=='__main__':unittest.main()

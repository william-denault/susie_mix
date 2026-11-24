import ast, contextlib, copy, hashlib, importlib.util, os, shutil, sys, tempfile, unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

BUNDLE=Path(os.environ.get('MEMORY24_BUNDLE','output/slider_prior_informed_memory24_2026-11-17')).resolve()
BASE=BUNDLE.parent/'slider_prior_informed_online_zero_v2_2026-11-17/runtime'
PREVIOUS=BUNDLE.parent/'slider_prior_informed_memory32_2026-11-17'
sys.path.insert(0,str(BUNDLE))
import support as s
import install as installer

@contextlib.contextmanager
def unlocked(path):yield

class ResourceTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='memory24-');self.project=Path(self.temp.name).resolve()
        self.branch=self.project/'workflows/slider_prior_informed_em';self.branch.mkdir(parents=True)
        shutil.copytree(BASE,self.branch/'code')
        self.previous=self.branch/'resource_controls'/s.PREVIOUS_TAG
        shutil.copytree(PREVIOUS,self.previous)
        self.cfg=dict(source=str(self.project),branch=str(self.branch),mode='online_from_zero',rho=.8,
          batch_size=300,passes=10,poll_seconds=60,workers=298,id='test123',bundle_sha256=s.sha(BASE/'SHA256SUMS'))
        (self.branch/'config.json').write_text(__import__('json').dumps(self.cfg))
        (self.branch/'INITIALIZED.json').write_text('{}')
        for file in ('model.rds','state.rds','stages.csv','progress.csv','initial_priors.csv'):
            (self.branch/file).write_bytes(('unchanged '+file).encode())
        frozen={f:s.sha(self.branch/f) for f in ('config.json','model.rds','stages.csv')}
        (self.branch/'frozen_inputs.json').write_text(__import__('json').dumps(frozen))
        self.mb=s.load_runtime(self.branch);self.record=self.branch/'repairs/memory24';self.record.mkdir(parents=True)
        self.worker,self.controller=self.mb.names(self.cfg)[1],self.mb.names(self.cfg)[0]
        self.task=self.register('200',['G1','G2','G3','G4'])
        self.rows=[self.row('200_1','RUNNING','None'),self.row('200_2','PENDING','Resources'),
          self.row('200_3','PENDING','Resources'),self.row('200_4','PENDING','JobHeldUser'),
          dict(job='9',array='9',name='slide_online_c_other',state='PENDING',reason='JobHeldUser',memory='16G',start='N/A')]
        self.rows[1]['memory']='32G'
        self.commands=[];self.race=False;self.fail_update=False;self.next_job=300
    def tearDown(self):self.temp.cleanup()
    def register(self,job,genes,stage=1):
        td=self.branch/'tasks'/('task_'+job);td.mkdir(parents=True)
        task=dict(directory=str(td),stage=stage,genes=genes,stage_dir='unused_in_resource_test',input_sha256='input')
        self.mb.atomic(td/'task.json',task);self.mb.atomic(td/'submission.json',dict(job=job,task=task))
        return task
    def row(self,jid,state,reason):
        return dict(job=jid,array=jid.split('_')[0],name=self.worker,state=state,reason=reason,memory='48G',start='N/A')
    def get_queue(self):return copy.deepcopy(self.rows)
    def run_command(self,cmd):
        self.commands.append(cmd);by_id={r['job']:r for r in self.rows}
        if cmd[0]=='scancel':
            self.assertTrue(all(by_id[j]['name']==self.controller for j in cmd[1:]))
            self.rows=[r for r in self.rows if r['job'] not in cmd[1:]]
        elif cmd[1]=='hold':
            for jid in cmd[2].split():
                if self.race and jid=='200_3':by_id[jid]['state']='RUNNING'
                by_id[jid]['reason']='JobHeldUser'
        elif cmd[1]=='update':
            self.assertEqual(cmd[3],'MinMemoryNode=24576')
            if self.fail_update:return SimpleNamespace(returncode=1,stderr='simulated denied memory change')
            for jid in cmd[2].split('=',1)[1].split(','):
                self.assertEqual(by_id[jid]['state'],'PENDING');self.assertEqual(by_id[jid]['reason'],'JobHeldUser')
                by_id[jid]['memory']='24G'
        elif cmd[1]=='release':
            for jid in cmd[2].split():by_id[jid]['reason']='Resources' if by_id[jid]['state']=='PENDING' else 'None'
        else:raise AssertionError(cmd)
        return SimpleNamespace(returncode=0,stderr='')
    def test_pending_only_and_existing_holds_preserved(self):
        n=s.tune_pending(self.mb,self.branch,self.record,self.get_queue,self.run_command)
        self.assertEqual(n,2);self.assertEqual([r['memory'] for r in self.rows[:4]],['48G','24G','24G','48G'])
        self.assertEqual(self.rows[3]['reason'],'JobHeldUser');self.assertEqual(self.rows[4]['reason'],'JobHeldUser')
        self.assertFalse(any('200_1' in str(c) or '200_4' in str(c) or "'9'" in str(c) for c in self.commands))
    def test_pending_to_running_race_is_never_resized(self):
        self.race=True;n=s.tune_pending(self.mb,self.branch,self.record,self.get_queue,self.run_command)
        self.assertEqual(n,1);self.assertEqual(self.rows[2]['memory'],'48G');self.assertEqual(self.rows[2]['reason'],'None')
    def test_denied_update_releases_only_own_holds(self):
        self.fail_update=True
        with self.assertRaisesRegex(RuntimeError,'simulated denied'):s.tune_pending(self.mb,self.branch,self.record,self.get_queue,self.run_command)
        self.assertEqual(self.rows[1]['reason'],'Resources');self.assertEqual(self.rows[2]['reason'],'Resources')
        self.assertEqual(self.rows[3]['reason'],'JobHeldUser')
    def test_journal_releases_interrupted_temporary_hold(self):
        self.rows[1]['reason']='JobHeldUser'
        self.mb.atomic(self.record/'holds_000001.json',dict(jobs=['200_2'],worker_name=self.worker,released=False))
        s.release_journal(self.mb,self.record,self.get_queue,self.run_command)
        self.assertEqual(self.rows[1]['reason'],'Resources');self.assertEqual(self.rows[3]['reason'],'JobHeldUser')
        s.release_journal(self.mb,self.record,self.get_queue,self.run_command);self.assertEqual(len(self.commands),1)
    def test_retry_uses_48g_and_is_not_reduced(self):
        self.assertEqual(s.task_memory(self.branch,self.task,existing=True,mb=self.mb),24576)
        retry=dict(self.task,directory='new')
        self.assertEqual(s.task_memory(self.branch,retry,mb=self.mb),49152)
        self.register('201',['G2']);self.rows.append(self.row('201_1','PENDING','Resources'))
        s.tune_pending(self.mb,self.branch,self.record,self.get_queue,self.run_command)
        self.assertEqual(self.rows[-1]['memory'],'48G')
    def test_unregistered_worker_blocks(self):
        self.rows.append(self.row('999_1','PENDING','Resources'))
        with self.assertRaisesRegex(RuntimeError,'Unregistered'):s.tune_pending(self.mb,self.branch,self.record,self.get_queue,self.run_command)
        self.assertFalse(self.commands)
    def test_controller_only_restart_and_order(self):
        self.rows += [dict(job='100',name=self.controller,state='RUNNING',reason='None'),
                      dict(job='101',name=self.controller,state='PENDING',reason='Dependency')]
        self.mb.atomic(self.branch/'last_controller.json',dict(job='101',command=['--dependency=afterany:100']))
        self.mb.atomic(self.branch/'heartbeat.json',dict(job='100'))
        s.stop_controllers(self.mb,self.branch,self.record,self.get_queue,self.run_command,sleep=lambda n:None)
        self.assertEqual(self.commands,[['scancel','101'],['scancel','100']])
        self.assertEqual(len(self.rows),5)
    def test_submission_receipts_and_controller_successor_route(self):
        s.adapt(self.mb,BUNDLE)
        with patch.object(self.mb.subprocess,'check_output',return_value='300\n') as submit:
            self.mb.submit(self.branch,'controller',[],dependency='100')
            cmd=submit.call_args.args[0]
            self.assertIn('--mem=16384',cmd);self.assertIn(str(BUNDLE/'controller_job'),cmd)
            self.assertEqual(cmd[-1],str(BUNDLE));self.assertIn('--dependency=afterany:100',cmd)
            self.assertEqual(self.mb.read(self.branch/'last_controller.json')['requested_memory_mib'],16384)
        newtd=self.branch/'tasks/task_new';newtd.mkdir()
        newtask=dict(self.task,genes=['NEW'],directory=str(newtd))
        with patch.object(self.mb.subprocess,'check_output',return_value='301\n') as submit:
            self.mb.submit(self.branch,'workers',[],task=newtask)
            self.assertIn('--mem=24576',submit.call_args.args[0])
            self.assertIn(str(self.branch/'code/worker_job'),submit.call_args.args[0])
            self.assertEqual(self.mb.read(newtd/'submission.json')['requested_memory_mib'],24576)
        self.assertFalse((self.branch/'pending_submission.json').exists())
    def test_retry_submission_and_ambiguous_ack(self):
        s.adapt(self.mb,BUNDLE)
        td=self.branch/'tasks/task_retry';td.mkdir();retry=dict(self.task,genes=['G1'],directory=str(td))
        with patch.object(self.mb.subprocess,'check_output',return_value='302\n') as submit:
            self.mb.submit(self.branch,'workers',[],task=retry);self.assertIn('--mem=49152',submit.call_args.args[0])
        with patch.object(self.mb.subprocess,'check_output',return_value='unrecognized'):
            with self.assertRaisesRegex(RuntimeError,'Ambiguous sbatch response'):self.mb.submit(self.branch,'controller',[])
        self.assertTrue((self.branch/'pending_submission.json').exists())
        with self.assertRaisesRegex(RuntimeError,'Ambiguous previous submission'):self.mb.submit(self.branch,'controller',[])
    def test_frozen_inputs_and_runtime_never_modified(self):
        protected=[p for p in (self.branch/'code').rglob('*') if p.is_file()]
        protected += [self.branch/n for n in ('config.json','frozen_inputs.json','model.rds','state.rds','stages.csv','progress.csv','initial_priors.csv')]
        before={str(p):s.sha(p) for p in protected}
        s.tune_pending(self.mb,self.branch,self.record,self.get_queue,self.run_command)
        s.copy_adapter(self.branch/'resource_controls'/s.TAG);s.adapt(self.mb,BUNDLE)
        self.assertEqual(before,{str(p):s.sha(p) for p in protected})
    def installer_setup(self):
        self.rows += [dict(job='100',array='100',name=self.controller,state='RUNNING',reason='None',memory='16G'),
                      dict(job='101',array='101',name=self.controller,state='PENDING',reason='Dependency',memory='16G')]
        self.mb.atomic(self.branch/'last_controller.json',dict(job='101',command=[
          '--dependency=afterany:100',str(self.previous/'controller_job'),str(self.branch),str(self.previous)]))
        self.mb.atomic(self.branch/'heartbeat.json',dict(job='100'))
    def fake_sbatch(self,cmd,**kwargs):
        self.assertEqual(cmd[0],'sbatch')
        self.commands.append(cmd)
        job=str(self.next_job);self.next_job+=1
        self.rows.append(dict(job=job,array=job,name=self.controller,state='PENDING',reason='BeginTime',memory='16G'))
        return job+'\n'
    @contextlib.contextmanager
    def installation_mocks(self):
        with patch.object(s,'load_runtime',return_value=self.mb),patch.object(self.mb,'lock',side_effect=unlocked),\
             patch.object(s,'queue',side_effect=lambda mb:self.get_queue()),patch.object(self.mb,'queue',side_effect=self.get_queue),\
             patch.object(s.subprocess,'run',side_effect=lambda cmd,**kwargs:self.run_command(cmd)),\
             patch.object(self.mb.subprocess,'check_output',side_effect=self.fake_sbatch):
            yield
    def test_install_and_repeat_preserve_scientific_state(self):
        self.installer_setup()
        results=self.project/'results_slide_prior_informed_em/iteration_000/results'
        results.mkdir(parents=True)
        (results/'COMPLETED_GENE.rds').write_bytes(b'completed gene fit, retained')
        receipt=results.parent/'batches/batch_001/receipts/COMPLETED_GENE.json'
        self.mb.atomic(receipt,dict(gene='COMPLETED_GENE',stage=1))
        paths=list((self.branch/'code').rglob('*'))+list(self.previous.rglob('*'))+[
          results/'COMPLETED_GENE.rds',receipt]+[self.branch/n for n in
          ('config.json','frozen_inputs.json','model.rds','state.rds','stages.csv','progress.csv','initial_priors.csv')]
        before={str(p):s.sha(p) for p in paths if p.is_file()}
        with self.installation_mocks():
            installer.install(self.branch)
            n_commands=len(self.commands);installer.install(self.branch)
            self.assertEqual(n_commands,len(self.commands))
        self.assertEqual(before,{str(p):s.sha(p) for p in paths if p.is_file()})
        status=self.mb.read(self.branch/'repairs'/s.TAG/'ACTIVE.json')
        self.assertEqual(status['pending_workers_updated'],2);self.assertIsNone(status['pending_update_error'])
        self.assertEqual(status['first_attempt_mib'],24576);self.assertEqual(status['retry_mib'],49152)
        self.assertEqual(status['previous_adapter'],s.PREVIOUS_TAG)
        self.assertEqual(self.rows[0]['job'],'200_1');self.assertEqual(self.rows[0]['state'],'RUNNING')
        self.assertEqual([cmd for cmd in self.commands if cmd[0]=='scancel'],[['scancel','101'],['scancel','100']])
    def test_denied_pending_change_still_starts_resource_controller(self):
        self.installer_setup();self.fail_update=True
        with self.installation_mocks():installer.install(self.branch)
        status=self.mb.read(self.branch/'repairs'/s.TAG/'ACTIVE.json')
        self.assertIn('simulated denied',status['pending_update_error'])
        self.assertEqual(status['job'],'300');self.assertEqual(self.rows[1]['reason'],'Resources')
        self.assertEqual(self.rows[1]['memory'],'32G')
    def test_held_informed_controller_is_not_restarted(self):
        self.installer_setup();self.rows[-1]['reason']='JobHeldUser'
        with self.assertRaisesRegex(RuntimeError,'controller is held'):
            s.stop_controllers(self.mb,self.branch,self.record,self.get_queue,self.run_command,sleep=lambda n:None)
        self.assertFalse(self.commands)
    def test_busy_controller_is_stopped_before_lock_acquisition(self):
        self.installer_setup()
        @contextlib.contextmanager
        def lock_after_stop(path):
            if path.name=='.controller.lock':
                self.assertFalse(any(r['name']==self.controller for r in self.rows))
            yield
        with self.installation_mocks(),patch.object(self.mb,'lock',side_effect=lock_after_stop):
            installer.install(self.branch)
    def test_python36_manifest_and_memory_units(self):
        for p in BUNDLE.glob('*.py'):ast.parse(p.read_text(),feature_version=(3,6))
        s.verify_self();self.assertEqual(s.memory_mib('24G'),24576);self.assertEqual(s.memory_mib('24576'),24576)

    def test_previous_adapter_corruption_blocks_before_job_changes(self):
        self.installer_setup()
        (self.previous/'support.py').write_text('changed adapter')
        with self.installation_mocks(),self.assertRaisesRegex(RuntimeError,'Changed file'):
            installer.install(self.branch)
        self.assertFalse(self.commands)
        self.assertFalse((self.branch/'resource_controls'/s.TAG).exists())

    def test_previous_manifest_change_blocks_before_job_changes(self):
        self.installer_setup()
        (self.previous/'SHA256SUMS').write_text('changed manifest')
        with self.installation_mocks(),self.assertRaisesRegex(RuntimeError,'manifest differs'):
            installer.install(self.branch)
        self.assertFalse(self.commands)

    def test_running_32g_and_admin_holds_keep_allocations(self):
        self.rows[0]['memory']='32G';self.rows[2]['reason']='JobHeldAdmin'
        n=s.tune_pending(self.mb,self.branch,self.record,self.get_queue,self.run_command)
        self.assertEqual(n,1)
        self.assertEqual(self.rows[0]['memory'],'32G');self.assertEqual(self.rows[0]['state'],'RUNNING')
        self.assertEqual(self.rows[2]['memory'],'48G');self.assertEqual(self.rows[2]['reason'],'JobHeldAdmin')

    def test_already_24g_pending_workers_are_not_held_again(self):
        self.rows[1]['memory']='24G';self.rows[2]['memory']='24576'
        n=s.tune_pending(self.mb,self.branch,self.record,self.get_queue,self.run_command)
        self.assertEqual(n,0);self.assertFalse(self.commands)

    def test_resume_after_controller_exit_keeps_24g_policy(self):
        self.installer_setup()
        with self.installation_mocks():
            installer.install(self.branch)
            self.rows=[r for r in self.rows if r['name']!=self.controller]
            installer.install(self.branch)
        submitted=[c for c in self.commands if c[0]=='sbatch']
        self.assertEqual(len(submitted),2)
        adapter=self.branch/'resource_controls'/s.TAG
        self.assertTrue(all(str(adapter/'controller_job') in c for c in submitted))
        status=self.mb.read(self.branch/'repairs'/s.TAG/'ACTIVE.json')
        self.assertEqual(status['job'],'301');self.assertEqual(status['first_attempt_mib'],24576)
        self.assertEqual(self.rows[0]['state'],'RUNNING')

    def test_retry_history_is_scoped_to_the_same_em_stage(self):
        self.assertEqual(s.task_memory(self.branch,dict(self.task,stage=2),mb=self.mb),24576)
        self.assertEqual(s.task_memory(self.branch,dict(self.task,genes=['G1','NEW']),mb=self.mb),49152)

    def test_interrupted_install_releases_own_hold_then_upgrades(self):
        self.installer_setup()
        record=self.branch/'repairs'/s.TAG;record.mkdir(parents=True)
        self.rows[1]['reason']='JobHeldUser'
        self.mb.atomic(record/'holds_000001.json',dict(jobs=['200_2'],worker_name=self.worker,released=False))
        with self.installation_mocks():installer.install(self.branch)
        self.assertEqual(self.commands[0],['scontrol','release','200_2'])
        self.assertEqual(self.rows[1]['memory'],'24G');self.assertEqual(self.rows[1]['reason'],'Resources')
        self.assertEqual(self.rows[3]['reason'],'JobHeldUser');self.assertEqual(self.rows[4]['reason'],'JobHeldUser')

    def test_unresolved_workflow_error_keeps_controller_and_workers(self):
        self.installer_setup();self.mb.atomic(self.branch/'ERROR.json',dict(error='existing error'))
        with self.installation_mocks(),self.assertRaisesRegex(RuntimeError,'ERROR.json'):
            installer.install(self.branch)
        self.assertFalse(self.commands)

    def test_successor_uses_installed_24g_adapter_once(self):
        adapter=self.branch/'resource_controls'/s.TAG;s.copy_adapter(adapter);s.adapt(self.mb,adapter)
        with patch.object(self.mb,'submission_queue',return_value=[]),\
             patch.object(self.mb.subprocess,'check_output',return_value='301\n') as submit:
            self.mb.ensure_controller_successor(self.branch,'300')
            self.mb.ensure_controller_successor(self.branch,'300')
        self.assertEqual(submit.call_count,1)
        cmd=submit.call_args.args[0]
        self.assertIn(str(adapter/'controller_job'),cmd);self.assertIn('--dependency=afterany:300',cmd)
        self.assertEqual(cmd[-1],str(adapter))

if __name__=='__main__':unittest.main()

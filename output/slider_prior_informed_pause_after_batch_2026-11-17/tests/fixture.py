import ast, contextlib, copy, importlib.util, io, json, os, shutil, subprocess, sys, tempfile, unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

BUNDLE=Path(os.environ.get('PAUSE_BUNDLE','output/slider_prior_informed_pause_after_batch_2026-11-17')).resolve()
BASE=BUNDLE.parent/'slider_prior_informed_online_zero_v2_2026-11-17/runtime'
PREVIOUS=BUNDLE.parent/'slider_prior_informed_memory24_2026-11-17'
sys.path.insert(0,str(BUNDLE))
import support as s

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


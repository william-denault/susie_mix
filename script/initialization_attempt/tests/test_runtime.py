import contextlib
import csv
import io
import json
import os
import sys
import tempfile
import unittest
import subprocess
import zipfile
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

BUNDLE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BUNDLE))
import runtime as r


@contextlib.contextmanager
def unlocked(path):
    yield


class StopTick(Exception):pass


class RuntimeTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='initialization-scan-')
        self.project=Path(self.temp.name).resolve();self.root=self.project/'initialization_attempt'
        self.source=self.project/'workflows/slider_prior_informed_em';self.source.mkdir(parents=True)
        (self.source/'model.rds').write_bytes(b'immutable frozen cohort and gene list')
        (self.source/'state.rds').write_bytes(b'active EM state untouched')
        self.rows=[];self.commands=[];self.serial=100;self.fail_dry=False;self.ambiguous=False;self.accounting=''
        self.patches=[patch.object(r,'DEFAULT_ROOT',self.root),patch.object(r,'SOURCE',self.source),
                      patch.dict(os.environ,{'USER':'test_user'}),
                      patch.object(r,'lock',side_effect=unlocked),patch.object(r,'queue',side_effect=lambda:list(self.rows)),
                      patch.object(r,'command',side_effect=self.command)]
        for p in self.patches:p.start()

    def tearDown(self):
        for p in reversed(self.patches):p.stop()
        self.temp.cleanup()

    def command(self,args):
        self.commands.append(args)
        self.assertIn(args[0],('sbatch','sacct'))
        if args[0]=='sacct':return SimpleNamespace(returncode=0,stdout=self.accounting,stderr='')
        self.assertIn('--account=pi-dfreedman',args);self.assertIn('--partition=caslake',args)
        if '--test-only' in args:return SimpleNamespace(returncode=int(self.fail_dry),stdout='',stderr='rejected' if self.fail_dry else '')
        jid=str(self.serial);self.serial+=1
        name=next(a.split('=',1)[1] for a in args if a.startswith('--job-name='))
        array=next((a.split('=',1)[1] for a in args if a.startswith('--array=')),None)
        indices=range(int(array.split('-')[1])+1) if array else [None]
        for index in indices:
            self.rows.append(dict(job=jid+('_'+str(index) if index is not None else ''),array=jid,name=name,state='PENDING',reason='Resources'))
        if self.ambiguous:raise subprocess.TimeoutExpired(args,120)
        return SimpleNamespace(returncode=0,stdout=jid+'\n',stderr='')

    def start(self):
        with contextlib.redirect_stdout(io.StringIO()):r.start(self.root)
        return r.config(self.root)

    def ready(self,n=2):
        cfg=self.start();self.rows=[]
        (self.root/'inputs/READY.rds').write_bytes(b'ready fixture')
        with (self.root/'inputs/genes.csv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=['index','gene']);writer.writeheader()
            for i in range(1,n+1):writer.writerow(dict(index=i,gene='GENE_'+str(i)))
        r.launch(self.root,cfg)
        return cfg,r.read(self.root/'jobs/control_initial.json')['job']

    def gene_receipt(self,index,completed=True):
        d=self.root/'genes'/('gene_%06d'%index);d.mkdir(parents=True,exist_ok=True)
        (d/'leads.rds').write_bytes(b'two leads per tissue')
        (d/'tissue_audit.csv').write_text('status\nok\n')
        value=dict(index=index,config_sha256=(self.root/'CONFIG_SHA256').read_text().strip(),
                   leads_md5=r.digest(d/'leads.rds','md5'),audit_md5=r.digest(d/'tissue_audit.csv','md5'))
        with (d/'DONE.tsv').open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(value),delimiter='\t');writer.writeheader();writer.writerow(value)
        if completed:r.atomic(d/'completed.json',dict(index=index,config_sha256=value['config_sha256'],
            sha256={n:r.digest(d/n) for n in ('leads.rds','tissue_audit.csv','DONE.tsv')}))

    def test_start_isolated_and_repeat_no_duplicate(self):
        before={p.name:p.read_bytes() for p in self.source.iterdir()}
        self.start();n=len(self.commands);self.start()
        self.assertEqual(len(self.commands),n)
        self.assertEqual(before,{p.name:p.read_bytes() for p in self.source.iterdir()})
        self.assertIn('--mem=48G',self.commands[-1])

    def test_nonempty_unowned_destination_refused(self):
        self.root.mkdir();(self.root/'valuable.txt').write_text('keep')
        with self.assertRaisesRegex(RuntimeError,'nonempty'):r.start(self.root)
        self.assertEqual((self.root/'valuable.txt').read_text(),'keep');self.assertFalse(self.commands)

    def test_preflight_rejection_submits_nothing(self):
        self.fail_dry=True
        with self.assertRaisesRegex(RuntimeError,'rejected'):self.start()
        self.assertEqual(len(self.commands),1)
        self.assertFalse(list((self.root/'jobs').glob('*.intent.json')))

    def test_ambiguous_ack_recovers_without_resubmission(self):
        self.ambiguous=True
        with self.assertRaises(subprocess.TimeoutExpired):self.start()
        self.assertTrue((self.root/'jobs/setup.intent.json').exists())
        cfg=r.config(self.root);n=len(self.commands);self.ambiguous=False
        job=r.submit(self.root,cfg,'setup','setup')
        self.assertEqual(job,'100');self.assertEqual(len(self.commands),n)
        self.assertFalse((self.root/'jobs/setup.intent.json').exists())

    def test_unresolved_intent_never_replayed(self):
        self.ambiguous=True
        with self.assertRaises(subprocess.TimeoutExpired):self.start()
        self.rows=[];self.ambiguous=False;n=len([c for c in self.commands if c[0]=='sbatch'])
        with self.assertRaisesRegex(RuntimeError,'Unresolved submission'):r.submit(self.root,r.config(self.root),'setup','setup')
        self.assertEqual(n,len([c for c in self.commands if c[0]=='sbatch']))

    def test_worker_cache_publishes_completion_without_refitting(self):
        cfg,_=self.ready();self.gene_receipt(1,completed=False)
        with patch.dict(os.environ,{'SLURM_ARRAY_TASK_ID':'0'}),patch.object(r.subprocess,'check_call',side_effect=AssertionError('no refit')):
            r.worker(self.root,dict(indices=[1]));r.worker(self.root,dict(indices=[1]))
        self.assertTrue(r.complete(self.root,1,cfg))

    def test_changed_completed_result_detected(self):
        cfg,_=self.ready();self.gene_receipt(1)
        (self.root/'genes/gene_000001/leads.rds').write_bytes(b'changed')
        with self.assertRaisesRegex(RuntimeError,'changed'):r.complete(self.root,1,cfg)

    def test_refill_submits_gene_array_and_reserves_successor(self):
        cfg,jid=self.ready()
        with patch.dict(os.environ,{'SLURM_JOB_ID':jid}),patch.object(r.time,'sleep',side_effect=StopTick),self.assertRaises(StopTick):
            r.controller(self.root,'control_initial')
        records=r.jobs(self.root);workers=[j for j in records if j['kind']=='worker']
        self.assertEqual(len(workers),1);self.assertEqual(workers[0]['indices'],[1,2])
        self.assertIn('--mem=8G',workers[0]['command'])
        successor=r.read(self.root/'jobs'/('control_after_'+jid+'.json'))
        self.assertIn('--dependency=afterany:'+jid,successor['command'])

    def test_counts_other_and_held_jobs_in_total_budget(self):
        cfg,jid=self.ready()
        self.rows.extend(dict(job=str(9000+i),array=str(9000+i),name='other',state='PENDING',reason='JobHeldUser') for i in range(997))
        before=list(self.rows)
        with patch.dict(os.environ,{'SLURM_JOB_ID':jid}),patch.object(r.time,'sleep',side_effect=StopTick),self.assertRaises(StopTick):
            r.controller(self.root,'control_initial')
        workers=[j for j in r.jobs(self.root) if j['kind']=='worker']
        self.assertEqual(len(workers[0]['indices']),1)
        self.assertEqual(len(self.rows),1000)
        self.assertEqual(before,self.rows[:len(before)])

    def test_all_done_launches_aggregation_automatically(self):
        cfg,jid=self.ready();self.gene_receipt(1);self.gene_receipt(2)
        with patch.dict(os.environ,{'SLURM_JOB_ID':jid}):r.controller(self.root,'control_initial')
        self.assertTrue((self.root/'jobs/aggregate.json').exists())
        self.assertFalse(any(j['kind']=='worker' for j in r.jobs(self.root)))
        with (self.root/'gene_outcomes.csv').open() as f:out=list(csv.DictReader(f))
        self.assertEqual([x['outcome'] for x in out],['completed','completed'])
        n=len(self.commands)
        with patch.dict(os.environ,{'SLURM_JOB_ID':'successor'}):r.controller(self.root,'unused')
        self.assertEqual(len(self.commands),n)

    def test_retry_planning_accounts_for_holds_accounting_lag_and_failure(self):
        records=[dict(kind='worker',indices=[1,2,3],time=1,job='10',attempt=1),
                 dict(kind='worker',indices=[4],time=2,job='20',attempt=3),
                 dict(kind='worker',indices=[6],time=3,job='30',attempt=1)]
        rows=[dict(job='10_1',state='PENDING',reason='JobHeldUser')]
        states={'10_2':'COMPLETED','20_0':'OUT_OF_MEMORY'}
        pending,failed=r.plan_work(range(1,7),records,rows,{1},{},states,{'10_2':0,'20_0':0},121)
        self.assertEqual(pending,[(3,2),(5,1)]);self.assertEqual(failed['4']['state'],'OUT_OF_MEMORY')
        pending,_=r.plan_work([3],records,[],set(),{},states,{},0)
        self.assertEqual(pending,[])

    def test_retry_resources_24g_then_48g(self):
        cfg,_=self.ready()
        r.submit(self.root,cfg,'retry2','worker',[1],2);r.submit(self.root,cfg,'retry3','worker',[2],3)
        self.assertIn('--mem=24G',self.commands[-2]);self.assertIn('--mem=48G',self.commands[-1])

    def test_missing_queue_output_is_not_empty_queue(self):
        with patch.object(r,'command',return_value=SimpleNamespace(returncode=1,stdout='',stderr='scheduler unavailable')), \
             self.assertRaisesRegex(RuntimeError,'no empty queue assumed'):
            r.query(['squeue'])

    def test_config_and_code_changes_rejected(self):
        self.start();(self.root/'settings.tsv').write_text('changed')
        with self.assertRaisesRegex(RuntimeError,'settings changed'):r.config(self.root)

    def test_resume_waits_for_accounting_before_creating_orchestrator(self):
        self.start();self.rows=[];n=len([c for c in self.commands if c[0]=='sbatch'])
        r.resume(self.root)
        self.assertEqual(n,len([c for c in self.commands if c[0]=='sbatch']))
        self.accounting='100|FAILED|1:0\n'
        r.resume(self.root)
        self.assertTrue((self.root/'jobs/setup_retry_001.json').exists())

    def test_resume_reuses_reserved_controller_and_archives_error(self):
        self.ready();r.atomic(self.root/'ERROR.json',dict(error='read outage'))
        n=len(self.commands);r.resume(self.root)
        self.assertEqual(len(self.commands),n)
        self.assertFalse((self.root/'ERROR.json').exists())
        self.assertEqual(len(list((self.root/'errors').glob('error_*.json'))),1)

    def test_midway2_rejected_before_any_action(self):
        with patch.object(r.socket,'gethostname',return_value='midway2-login1'),self.assertRaisesRegex(RuntimeError,'Midway3'):
            r.main()
        self.assertFalse(self.commands)

    def test_bundle_integrity_and_no_cancellation_tools(self):
        r.verify_code(BUNDLE)
        self.assertNotIn('scancel',(BUNDLE/'runtime.py').read_text())
        self.assertNotIn('scontrol',(BUNDLE/'runtime.py').read_text())
        archive=BUNDLE.parent/'slider_initialization_attempt_midway3_rcc_2026-11-17.zip'
        with zipfile.ZipFile(archive) as z:
            self.assertIsNone(z.testzip())
            for item in z.infolist():self.assertEqual(z.read(item),(BUNDLE/item.filename.split('/',1)[1]).read_bytes())


if __name__=='__main__':unittest.main()

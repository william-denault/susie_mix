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


class StopTick(Exception):pass


class RepairTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='memory-repair-')
        self.source=Path(self.temp.name).resolve()/'initialization_attempt';self.source.mkdir()
        self.root=self.source/'run_susie_2026-11-19';self.data=self.source/'data';self.data.mkdir()
        self.original={'config.json':'{"identity":"original failed scan"}',
          'inputs/READY.rds':'frozen READY','inputs/covariates.rds':'frozen covariates',
          'inputs/data_manifest.csv':'path,bytes\nfixture,7\n',
          'inputs/genes.csv':'index,gene,status,chromosome,tss\n'+''.join('%d,G%d,ready,%d,32000000\n'%(i,i,i) for i in range(1,7)),
          'SUMMARY_DONE.json':'{"status":"COMPLETE_WITH_FAILURES","failed_genes":18263}',
          'summary/old_empty_export':'preserve old failed reports'}
        for i in range(1,7):self.original['inputs/genes/gene_%06d.rds'%i]='cached expression '+str(i)
        for name in ('plink2',)+tuple('GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_866Indiv'+s for s in ('.bed','.bim','.fam')):
            self.original['data/'+name]='genotype fixture'
        for name,value in self.original.items():
            p=self.source/name;p.parent.mkdir(parents=True,exist_ok=True);p.write_text(value)
        self.rows=[];self.calls=[];self.serial=100;self.states='';self.ambiguous=False;self.fail_dry=False
        self.patches=[patch.object(r,'SOURCE',self.source),patch.object(r,'DEFAULT_ROOT',self.root),
          patch.object(r,'source_config',return_value={'datadir':str(self.data)}),
          patch.object(r,'ensure_environment'),patch.object(r,'verify_environment'),
          patch.object(r.b,'lock',side_effect=unlocked),patch.object(r.b,'queue',side_effect=lambda:list(self.rows)),
          patch.object(r.b,'command',side_effect=self.command),patch.dict(os.environ,{'USER':'fixture_user'})]
        for p in self.patches:p.start()

    def tearDown(self):
        for name,value in self.original.items():self.assertEqual((self.source/name).read_text(),value)
        for p in reversed(self.patches):p.stop()
        self.temp.cleanup()

    def command(self,args):
        self.calls.append(args);self.assertIn(args[0],('sbatch','sacct'))
        if args[0]=='sacct':return SimpleNamespace(returncode=0,stdout=self.states,stderr='')
        self.assertIn('--account=pi-dfreedman',args);self.assertIn('--partition=caslake',args)
        if '--test-only' in args:return SimpleNamespace(returncode=int(self.fail_dry),stdout='',stderr='rejected')
        self.serial+=1;parent=str(self.serial)
        name=next(x.split('=',1)[1] for x in args if x.startswith('--job-name='))
        array=next((x.split('=',1)[1] for x in args if x.startswith('--array=')),None)
        tasks=range(int(array.split('-')[1])+1) if array else [None]
        for i in tasks:self.rows.append(dict(job=parent+('_'+str(i) if i is not None else ''),array=parent,name=name,state='PENDING',reason='Priority'))
        if self.ambiguous:raise subprocess.TimeoutExpired(args,120)
        return SimpleNamespace(returncode=0,stdout=parent+'\n',stderr='')

    def start(self):
        with contextlib.redirect_stdout(io.StringIO()):r.start(self.root)
        return r.config(self.root)

    def prepare(self):
        cfg=self.start()
        def fake(args):
            self.assertTrue(args[2].endswith('prepare.R'))
            for name in ('READY.rds','genes.csv'):shutil.copyfile(str(self.source/'inputs'/name),str(self.root/'inputs'/name))
            lines=(self.source/'inputs/genes.csv').read_text().splitlines()
            (self.root/'inputs/smoke_genes.csv').write_text('\n'.join(lines[:4])+'\n')
        with patch.object(r.subprocess,'check_call',side_effect=fake):r.prepare(self.root,cfg)
        return cfg

    def gene_receipt(self,index):
        d=self.root/'genes'/('gene_%06d'%index);d.mkdir(exist_ok=True)
        (d/'gene_likelihoods.rds').write_bytes(b'valid fixture leads');(d/'tissue_audit.csv').write_bytes(b'valid audit')
        row=dict(index=index,fit_method='susie_slider_L1_EM',config_sha256=r.b.digest(self.root/'config.json'),likelihood_md5=r.b.digest(d/'gene_likelihoods.rds','md5'),audit_md5=r.b.digest(d/'tissue_audit.csv','md5'))
        with (d/'DONE.tsv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(row),delimiter='\t');w.writeheader();w.writerow(row)
        r.atomic(d/'completed.json',dict(model=r.MODEL,index=index,config_sha256=row['config_sha256'],cached_input_sha256=r.gene_cache(self.root,index),
          sha256={n:r.b.digest(d/n) for n in ('gene_likelihoods.rds','tissue_audit.csv','DONE.tsv')}))

    def passing_report(self,cfg):
        for i in (1,2,3):self.gene_receipt(i)
        r.write_outcomes(self.root,'smoke',r.manifest(self.root,'smoke'),{})
        def fake(args):
            stage=Path(args[4]);(stage/'matrix.rds').write_bytes(b'validated 17-column likelihoods')
            (stage/'validation.tsv').write_text('scope\tgenes\tvalid_lead_rows\tlikelihood_rows\tunavailable_rows\tfailed_genes\nsmoke\t3\t6\t6\t0\t0\n')
        with patch.object(r.subprocess,'check_call',side_effect=fake):r.report(self.root,cfg,'smoke')

    def test_start_only_prepare_no_full_restart(self):
        self.start();self.assertEqual(len(r.b.jobs(self.root)),1)
        self.assertEqual(r.b.jobs(self.root)[0]['kind'],'prepare')
        self.assertFalse((self.root/'FULL_ENABLED.json').exists())
        n=len(self.calls);self.start();self.assertEqual(n,len(self.calls))

    def test_prepare_reuses_cache_without_copying_gene_data(self):
        self.prepare();self.assertEqual(len(r.ready(self.root)['genes']),6)
        self.assertFalse((self.root/'inputs/genes').exists())
        self.assertEqual([int(x['index']) for x in r.manifest(self.root,'smoke')],[1,2,3])

    def test_full_refused_without_smoke_pass(self):
        self.prepare();before=len(self.calls)
        with self.assertRaises((RuntimeError,FileNotFoundError)):r.full(self.root)
        self.assertEqual(len(self.calls),before);self.assertFalse((self.root/'FULL_ENABLED.json').exists())

    def test_smoke_cannot_submit_fourth_gene(self):
        cfg=self.prepare()
        with self.assertRaises(RuntimeError):r.submit(self.root,cfg,'wrong','worker','smoke',[4])

    def test_worker_memory_requests_increase_on_retry(self):
        cfg=self.prepare()
        r.submit(self.root,cfg,'smoke_first','worker','smoke',[1],1)
        r.submit(self.root,cfg,'smoke_retry','worker','smoke',[1],2)
        self.assertIn('--mem=24G',self.calls[-2]);self.assertIn('--mem=48G',self.calls[-1])

    def test_R_receives_workspace_and_allocation_for_each_attempt(self):
        cfg=self.prepare()
        for index,attempt,mem,work in ((1,1,'24576','18432'),(2,2,'49152','36864')):
            def fake(args,env):
                self.assertEqual(env['SCAN_JOB_MEMORY_MIB'],mem);self.assertEqual(env['SCAN_PLINK_MEMORY_MIB'],work)
                self.gene_receipt(index)
            with patch.dict(os.environ,{'SLURM_ARRAY_TASK_ID':'0'}),patch.object(r.subprocess,'check_call',side_effect=fake):
                r.worker(self.root,cfg,dict(indices=[index],attempt=attempt))
            self.assertTrue(r.complete(self.root,index,cfg))

    def test_completed_gene_skips_R(self):
        cfg=self.prepare();self.gene_receipt(1)
        with patch.dict(os.environ,{'SLURM_ARRAY_TASK_ID':'0'}),patch.object(r.subprocess,'check_call') as call:
            r.worker(self.root,cfg,dict(indices=[1],attempt=1));call.assert_not_called()

    def test_worker_failure_records_actual_workspace(self):
        cfg=self.prepare()
        with patch.dict(os.environ,{'SLURM_ARRAY_TASK_ID':'0'}),patch.object(r.subprocess,'check_call',side_effect=RuntimeError('PLINK OOM')):
            with self.assertRaises(RuntimeError):r.worker(self.root,cfg,dict(indices=[1],attempt=2))
        value=r.b.read(self.root/'errors/gene_000001_attempt_2.json');self.assertEqual(value['plink_workspace_mib'],36864)
        self.assertFalse((self.root/'genes/gene_000001/completed.json').exists())

    def test_retry_grace_and_two_attempt_ceiling(self):
        self.prepare()
        job=dict(kind='worker',indices=[1],time=1,job='100',attempt=1)
        state={'100_0':'FAILED'};terminal={}
        p,f=r.plan([1],[job],[],set(),{},state,terminal,0);self.assertFalse(p)
        p,f=r.plan([1],[job],[],set(),{},state,terminal,121);self.assertEqual(p,[(1,2)])
        job['attempt']=2
        p,f=r.plan([1],[job],[],set(),{},state,terminal,122);self.assertFalse(p);self.assertEqual(f['1']['attempts'],2)
        p,f=r.plan([1],[job],[dict(job='100_0')],set(),{},state,terminal,123);self.assertFalse(p);self.assertFalse(f)

    def test_smoke_controller_submits_exactly_three(self):
        cfg=self.prepare()
        with patch.dict(os.environ,{'SLURM_JOB_ID':'101'}),patch.object(r.time,'sleep',side_effect=StopTick):
            with self.assertRaises(StopTick):r.controller(self.root,cfg,'smoke')
        workers=[j for j in r.b.jobs(self.root) if j['kind']=='worker']
        self.assertEqual(len(workers),1);self.assertEqual(workers[0]['indices'],[1,2,3])
        self.assertFalse((self.root/'FULL_ENABLED.json').exists())

    def test_prepare_job_automatically_launches_only_smoke_controller(self):
        self.prepare();job=r.b.jobs(self.root)[0]
        with patch.dict(os.environ,{'SLURM_JOB_ID':job['job'],'SLURM_JOB_ACCOUNT':'pi-dfreedman','SLURM_JOB_PARTITION':'caslake'}):
            r.run_job(self.root,job['key'])
        latest=r.b.jobs(self.root)[-1]
        controllers=[j for j in r.b.jobs(self.root) if j['kind']=='controller']
        self.assertEqual(len(controllers),1);self.assertEqual(controllers[0]['scope'],'smoke')
        self.assertIn('--dependency=afterok:'+job['job'],controllers[0]['command'])
        self.assertFalse((self.root/'FULL_ENABLED.json').exists())

    def test_completed_smoke_automatically_submits_report(self):
        cfg=self.prepare()
        for i in (1,2,3):self.gene_receipt(i)
        with patch.dict(os.environ,{'SLURM_JOB_ID':'101'}):r.controller(self.root,cfg,'smoke')
        reports=[j for j in r.b.jobs(self.root) if j['kind']=='report']
        self.assertEqual(len(reports),1);self.assertEqual(reports[0]['scope'],'smoke')
        self.assertEqual(len(r.rows_csv(self.root/'smoke_gene_outcomes.csv')),3)

    def test_successful_smoke_publishes_pass_without_full_submission(self):
        cfg=self.prepare();n=len(self.calls);self.passing_report(cfg)
        r.smoke_gate(self.root);self.assertEqual(len(self.calls),n);self.assertFalse((self.root/'FULL_ENABLED.json').exists())

    def test_full_explicit_launch_and_smoke_fit_reuse(self):
        cfg=self.prepare();self.passing_report(cfg);r.full(self.root)
        self.assertTrue((self.root/'FULL_ENABLED.json').exists())
        with patch.dict(os.environ,{'SLURM_JOB_ID':'200'}),patch.object(r.time,'sleep',side_effect=StopTick):
            with self.assertRaises(StopTick):r.controller(self.root,cfg,'full')
        workers=[j for j in r.b.jobs(self.root) if j['kind']=='worker']
        self.assertEqual(workers[-1]['indices'],[4,5,6])

    def test_tampered_smoke_report_blocks_full(self):
        cfg=self.prepare();self.passing_report(cfg)
        (self.root/'reports/smoke/matrix.rds').write_bytes(b'changed')
        with self.assertRaises(RuntimeError):r.full(self.root)
        self.assertFalse((self.root/'FULL_ENABLED.json').exists())

    def test_empty_report_cannot_pass(self):
        cfg=self.prepare();r.write_outcomes(self.root,'smoke',r.manifest(self.root,'smoke'),{})
        def fake(args):(Path(args[4])/'validation.tsv').write_text('genes\tlikelihood_rows\tfailed_genes\n3\t0\t0\n')
        with patch.object(r.subprocess,'check_call',side_effect=fake):
            with self.assertRaises(RuntimeError):r.report(self.root,cfg,'smoke')
        self.assertFalse((self.root/'SMOKE_PASS.json').exists());self.assertFalse((self.root/'reports/smoke').exists())

    def test_failed_report_never_publishes(self):
        cfg=self.prepare();r.write_outcomes(self.root,'smoke',r.manifest(self.root,'smoke'),{})
        with patch.object(r.subprocess,'check_call',side_effect=RuntimeError('zero usable genes')):
            with self.assertRaises(RuntimeError):r.report(self.root,cfg,'smoke')
        self.assertFalse((self.root/'SMOKE_PASS.json').exists())

    def test_full_safety_stop_after_five_failed_genes(self):
        cfg=self.prepare();self.passing_report(cfg);r.full(self.root)
        r.atomic(self.root/'full_failures.json',{str(i):dict(state='FAILED') for i in range(10,15)})
        with patch.dict(os.environ,{'SLURM_JOB_ID':'200'}):
            with self.assertRaisesRegex(RuntimeError,'five genes'):r.controller(self.root,cfg,'full')
        self.assertFalse([j for j in r.b.jobs(self.root) if j['kind']=='worker'])

    def test_active_other_jobs_reduce_submission_capacity(self):
        cfg=self.prepare();self.passing_report(cfg);r.full(self.root)
        self.rows=[dict(job=str(i),name='other',state='PENDING',reason='JobHeldUser') for i in range(999)]
        with patch.dict(os.environ,{'SLURM_JOB_ID':'200'}),patch.object(r.time,'sleep',side_effect=StopTick):
            with self.assertRaises(StopTick):r.controller(self.root,cfg,'full')
        workers=[j for j in r.b.jobs(self.root) if j['kind']=='worker'];self.assertEqual(workers[-1]['indices'],[4])

    def test_unknown_submission_reconciles_without_replay(self):
        self.ambiguous=True
        with self.assertRaises(subprocess.TimeoutExpired):self.start()
        count=len(self.calls);self.ambiguous=False;self.start();self.assertEqual(len(self.calls),count)

    def test_unknown_submission_missing_queue_blocks(self):
        self.ambiguous=True
        with self.assertRaises(subprocess.TimeoutExpired):self.start()
        self.ambiguous=False;self.rows=[]
        with self.assertRaises(RuntimeError):self.start()
        self.assertEqual(sum(c[0]=='sbatch' and '--test-only' not in c for c in self.calls),1)

    def test_dry_run_failure_no_submission(self):
        self.fail_dry=True
        with self.assertRaises(RuntimeError):self.start()
        self.assertFalse(self.rows)

    def test_accounting_lag_no_duplicate_orchestrator(self):
        self.start();self.rows=[];self.start();self.assertEqual(len(r.b.jobs(self.root)),1)

    def test_nonempty_root_refused(self):
        self.root.mkdir();(self.root/'precious').write_text('keep')
        with self.assertRaises(RuntimeError):self.start()
        self.assertFalse(self.calls)

    def test_corrupt_cache_manifest_refused(self):
        self.prepare();(self.root/'CACHE_MANIFEST.json').write_text('{}')
        with self.assertRaises(RuntimeError):r.ready(self.root)

    def test_source_genotype_changed_refused(self):
        self.prepare();path=self.data/'plink2';original=path.read_bytes()
        path.write_bytes(b'changed binary')
        try:
            with self.assertRaises(RuntimeError):r.ready(self.root)
        finally:path.write_bytes(original)

    def test_source_gene_changed_refused(self):
        self.prepare();path=self.source/'inputs/genes/gene_000001.rds';original=path.read_bytes()
        path.write_bytes(b'changed expression')
        try:
            with self.assertRaises(RuntimeError):r.gene_cache(self.root,1)
        finally:path.write_bytes(original)

    def test_no_success_marker_after_partial_smoke(self):
        cfg=self.prepare();r.write_outcomes(self.root,'smoke',r.manifest(self.root,'smoke'),{})
        def fake(args):(Path(args[4])/'validation.tsv').write_text('genes\tlikelihood_rows\tfailed_genes\n3\t4\t1\n')
        with patch.object(r.subprocess,'check_call',side_effect=fake):
            with self.assertRaises(RuntimeError):r.report(self.root,cfg,'smoke')
        self.assertFalse((self.root/'SMOKE_PASS.json').exists())


if __name__=='__main__':unittest.main(verbosity=2)

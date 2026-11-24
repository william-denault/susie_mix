"""Synthetic filesystem tests. Production paths are never inspected or changed."""
import contextlib
import io
import json
import os
from pathlib import Path
import shutil
import sqlite3
import subprocess
import tempfile
import types
import unittest
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
WORKSPACE = HERE.parent.parent.resolve()
SCRIPT = HERE/'clean_slider_old_scratch_001_023_v2.sh'
code = SCRIPT.read_text(encoding='utf-8').split("<<'PY'\n",1)[1].rsplit('\nPY',1)[0]
c = types.ModuleType('cleanup'); c.__file__=str(SCRIPT)
exec(compile(code,str(SCRIPT),'exec'),c.__dict__)


def put(path,content=b'fixture'):
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(content)


class CleanupTests(unittest.TestCase):
    def setUp(self):
        temp = WORKSPACE/'tmp'; temp.mkdir(exist_ok=True)
        self.base = Path(tempfile.mkdtemp(prefix='scratch_cleanup_test_',dir=str(temp))).resolve()
        self.project = self.base/'project'; self.project.mkdir()
        self.root = self.project/'results_slide_prior_em'; self.root.mkdir()
        self.db = sqlite3.connect(':memory:')

    def tearDown(self):
        self.db.close()
        # Explicit containment check before recursive fixture removal on Windows.
        if self.base.parent != (WORKSPACE/'tmp').resolve() or not self.base.name.startswith('scratch_cleanup_test_'):
            raise RuntimeError('Unsafe test cleanup target')
        shutil.rmtree(str(self.base))

    def retired(self,i=4):
        d = self.root/('iteration_%03d'%i); d.mkdir(exist_ok=True)
        (d/'online_retirement.json').write_text(json.dumps(dict(history_preserved=True,
            before_iteration=26,workflow=str(self.project/c.WORKFLOW))))
        return d

    def inventory(self):
        with contextlib.redirect_stdout(io.StringIO()): c.inventory(self.project,self.db)

    def test_exact_scope_and_preservation(self):
        targets=[]; preserved=[]
        for i in (1,4,23):
            d=self.retired(i)
            for rel in ('recovery/attempts/A.rds','recovery/gene_locks/A.lock',
                        'temp_plink/recovery/A/plink.raw','temp_plink/recovery/A/.hidden.log'):
                p=d/rel;put(p);targets.append(p)
            for rel in ('priors.csv','proposed_priors.csv','prior_history.csv','settings.rds',
                        'results/A.rds','recovery/state.rds','recovery/audit.csv',
                        'recovery/parallel/index.rds','recovery/parallel/pooled.rds',
                        'recovery/parallel/COMPLETE.rds','recovery/parallel/summaries/A.rds',
                        'batches/batch_01/history.csv','batches/batch_01/input.rds',
                        'batches/batch_01/commit.rds','batches/batch_01/attempts/A.json',
                        'batches/batch_01/temp_plink/A.raw','recovery/attempts/unknown.txt'):
                p=d/rel;put(p);preserved.append(p)
        for i in (0,24,25,26):
            p=self.root/('iteration_%03d'%i)/'temp_plink/A.raw';put(p);preserved.append(p)
        for rel in ('initialization_attempt/inputs/genes/A.rds',
                    'experiments/slider_l1_initialization/run_susie_2026-11-19/genes/gene_000001/checkpoint.rds',
                    c.WORKFLOW+'/state.rds'):
            p=self.project/rel;put(p);preserved.append(p)
        before={p:c.sha(p) for p in preserved}
        directories={p for p in self.project.rglob('*') if p.is_dir()}
        self.inventory()
        self.assertTrue(all(p.exists() for p in targets)) # preview is non-destructive
        self.assertEqual(c.remove_files(self.project,self.db,lambda:None),len(targets))
        self.assertTrue(all(not p.exists() for p in targets))
        self.assertEqual(before,{p:c.sha(p) for p in preserved})
        self.assertEqual(directories,{p for p in self.project.rglob('*') if p.is_dir()})

    def test_boundary_and_traversal(self):
        for rel in ('../outside','/absolute','results_slide_prior_em/iteration_024/temp_plink/a',
                    'results_slide_prior_em/iteration_001/results/a.rds'):
            self.assertFalse(c.selected(rel))
        for rel in ('../outside','/absolute'):
            with self.assertRaises(RuntimeError): c.safe_path(self.project,rel)

    def test_retirement_required(self):
        d=self.root/'iteration_004';put(d/'temp_plink/A.raw')
        with self.assertRaises(FileNotFoundError): self.inventory()
        self.assertTrue((d/'temp_plink/A.raw').exists())

    def test_retirement_too_recent_refused(self):
        d=self.retired();p=d/'online_retirement.json'
        r=json.loads(p.read_text());r['before_iteration']=5;p.write_text(json.dumps(r))
        with self.assertRaises(RuntimeError): self.inventory()

    def test_changed_file_is_retained(self):
        p=self.retired()/'temp_plink/A.raw';put(p)
        self.inventory();p.write_bytes(b'changed after inventory')
        with self.assertRaises(RuntimeError): c.remove_files(self.project,self.db,lambda:None)
        self.assertTrue(p.exists())

    def test_partial_cleanup_can_be_rerun(self):
        d=self.retired();a=d/'temp_plink/A.raw';b=d/'temp_plink/B.raw'
        put(a);put(b);self.inventory();a.unlink()
        self.db.close();self.db=sqlite3.connect(':memory:');self.inventory()
        self.assertEqual(c.remove_files(self.project,self.db,lambda:None),1)
        self.db.close();self.db=sqlite3.connect(':memory:');self.inventory()
        self.assertEqual(c.remove_files(self.project,self.db,lambda:None),0)

    def test_guard_change_blocks_removal(self):
        p=self.retired()/'temp_plink/A.raw';put(p);self.inventory()
        guard=self.project/'state';put(guard);guards={str(guard):c.sha(guard)}
        guard.write_bytes(b'new')
        with self.assertRaises(RuntimeError):
            c.remove_files(self.project,self.db,lambda:c.verify_guards(guards))
        self.assertTrue(p.exists())

    def test_link_refused(self):
        d=self.retired();outside=self.base/'outside';put(outside)
        target=d/'temp_plink';target.mkdir()
        link=target/'A.raw'
        try: link.symlink_to(outside)
        except OSError: self.skipTest('Symlink creation unavailable on this Windows account')
        with self.assertRaises(RuntimeError): self.inventory()
        self.assertTrue(outside.exists())

    def test_symlink_component_guard(self):
        p=self.retired()/'temp_plink/A.raw';put(p)
        original=Path.is_junction if hasattr(Path,'is_junction') else None
        if original is None: self.skipTest('junction method unavailable')
        with patch.object(Path,'is_junction',lambda path:path.name=='temp_plink'):
            with self.assertRaises(RuntimeError): c.safe_path(self.project,p.relative_to(self.project))

    def test_queue_guard(self):
        c.queue_guard('1|slide_online_c_5af269|PENDING|JobHeldUser\n2|l1_d716c_full_genes_00001|RUNNING|None')
        for row in ('1|slide_online_f_5af269|RUNNING|None',
                    '1|slide_inplace_fit|PENDING|Resources',
                    '1|em_susie_slide_prior|COMPLETING|None',
                    '1|slide_online_c_5af269|PENDING|Dependency','malformed'):
            with self.assertRaises(RuntimeError): c.queue_guard(row)

    def test_prior_snapshot_roundtrip(self):
        for n in ('grid.csv','prior_history.csv','prior_history_long.csv','online_latest_priors.csv','iteration_summary.csv'):
            put(self.root/n,('content for '+n).encode())
        out=self.base/'archive';out.mkdir();c.snapshot_priors(self.project,out)
        self.assertEqual((out/'prior_snapshot.sha256').read_text().split()[0],c.sha(out/'prior_snapshot.tar.gz'))

    def test_separate_informed_jobs_keep_running(self):
        branch=self.project/'workflows/slider_prior_informed_em';branch.mkdir(parents=True)
        (branch/'config.json').write_text(json.dumps(dict(source=str(self.project),id='b81f84')))
        plan=branch/'stages.csv'
        plan.write_text('directory,results_dir\n../../results_slide_prior_informed_em/iteration_000/batches/batch_001,../../results_slide_prior_informed_em/iteration_000/results\n')
        allowed=c.informed_job_names(self.project)
        queue='\n'.join(('50277787|slide_informed_c_b81f84|PENDING|Dependency',
                         '50275942|slide_informed_c_b81f84|PENDING|Dependency',
                         '50213600|slide_online_c_5af269|PENDING|JobHeldUser',
                         '50220957|slide_informed_c_b81f84|RUNNING|None',
                         '50279748_289|slide_informed_f_b81f84|RUNNING|None'))
        c.queue_guard(queue,allowed)
        for name in ('slide_informed_f_abcdef','slide_inplace_fit','slide_online_c_5af269'):
            with self.assertRaises(RuntimeError):c.queue_guard('1|'+name+'|RUNNING|None',allowed)
        # A nominally informed workflow pointing into the cleanup tree must fail.
        plan.write_text('directory,results_dir\n../../results_slide_prior_em/iteration_004/temp_plink,../../results_slide_prior_informed_em/iteration_000/results\n')
        with self.assertRaises(RuntimeError):c.informed_job_names(self.project)

    def test_informed_identity_must_match_project(self):
        branch=self.project/'workflows/slider_prior_informed_em';branch.mkdir(parents=True)
        (branch/'config.json').write_text(json.dumps(dict(source=str(self.base/'other'),id='b81f84')))
        with self.assertRaises(RuntimeError):c.informed_job_names(self.project)

    def test_real_r_checkpoint_validation(self):
        rscript=os.environ.get('RSCRIPT')
        if not rscript: self.skipTest('Set RSCRIPT for actual base-R validation')
        b=self.project/c.WORKFLOW;b.mkdir(parents=True)
        put(b/'seed/READY.json',b'{}');put(b/'frozen_inputs.json',b'{}')
        (b/'config.json').write_text(json.dumps(dict(source=str(self.project),source_iteration=14)))
        # A realistic 18,263-row latest-fit index; a small shared fixture file keeps testing fast.
        fixture=r'''
p<-commandArgs(TRUE)[1];b<-file.path(p,"workflows/slider_online_015_025")
dir.create(file.path(p,"results_slide_prior_em/iteration_024/results"),recursive=TRUE)
fit<-file.path(p,"results_slide_prior_em/iteration_024/results/A.rds");saveRDS(1,fit)
prior<-file.path(p,"results_slide_prior_em/iteration_024/priors.csv");writeLines("prior",prior)
s<-list(stage=2L,latest=data.frame(gene=paste0("G",1:18263),path=fit,priors=prior))
saveRDS(s,file.path(b,"state.rds"));saveRDS(list(),file.path(b,"model.rds"))
write.csv(data.frame(stage=2L),file.path(b,"progress.csv"),row.names=FALSE)
plan<-data.frame(stage=1:3,iteration=23:25,directory=paste0("../../results_slide_prior_em/iteration_0",23:25,"/batches/batch_01"))
write.csv(plan,file.path(b,"stages.csv"),row.names=FALSE)
for(d in plan$directory) {dir.create(file.path(b,d),recursive=TRUE);writeLines("history",file.path(b,d,"history.csv"))}
x<-list(stage=3L,warm=s$latest[1,,drop=FALSE],previous_state_md5=unname(tools::md5sum(file.path(b,"state.rds"))))
saveRDS(x,file.path(b,plan$directory[3],"input.rds"))
'''
        subprocess.run([rscript,'--vanilla','-',str(self.project)],input=fixture,universal_newlines=True,check=True,stdout=subprocess.PIPE)
        with contextlib.redirect_stdout(io.StringIO()): guards=c.restart_check(self.project)
        self.assertIn(str((b/'state.rds').resolve()).replace('\\','/'),guards)
        old=self.root/'iteration_004/results/old.rds';put(old)
        mutation=r'''
p<-commandArgs(TRUE)[1];b<-file.path(p,"workflows/slider_online_015_025")
sf<-file.path(b,"state.rds");s<-readRDS(sf)
s$latest$path[1]<-file.path(p,"results_slide_prior_em/iteration_004/results/old.rds")
saveRDS(s,sf)
f<-file.path(p,"results_slide_prior_em/iteration_025/batches/batch_01/input.rds")
x<-readRDS(f);x$previous_state_md5<-unname(tools::md5sum(sf));saveRDS(x,f)
'''
        # A legitimate live reference into the requested old range must prevent cleaning.
        subprocess.run([rscript,'--vanilla','-',str(self.project)],input=mutation,universal_newlines=True,check=True,stdout=subprocess.PIPE)
        with self.assertRaises(subprocess.CalledProcessError), contextlib.redirect_stdout(io.StringIO()):
            c.restart_check(self.project)
        # Restore the fixture, then independently check a missing current fit.
        subprocess.run([rscript,'--vanilla','-',str(self.project)],input=fixture,universal_newlines=True,check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        (self.root/'iteration_024/results/A.rds').unlink()
        with self.assertRaises(subprocess.CalledProcessError), contextlib.redirect_stdout(io.StringIO()):
            c.restart_check(self.project)


if __name__=='__main__': unittest.main()

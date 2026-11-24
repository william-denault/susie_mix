import contextlib, hashlib, importlib.util, os, shutil, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import patch

BUNDLE=Path(os.environ.get('ONLINE_ZERO_BUNDLE','output/slider_prior_informed_online_zero_v2_2026-11-17')).resolve()
BASE=BUNDLE.parent/'slider_prior_informed_em_2026-11-16'
HELD=BUNDLE.parent/'slider_prior_informed_em_held_fix_2026-11-16'
spec=importlib.util.spec_from_file_location('online_zero_test_migration',BUNDLE/'migrate.py')
m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
mb=m.module(BUNDLE/'runtime/minibatch.py','migration_test_runtime')

@contextlib.contextmanager
def unlocked(path):yield

class MigrationTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='online-migrate-');self.project=Path(self.temp.name).resolve()
        self.branch=self.project/'workflows/slider_prior_informed_em';self.branch.mkdir(parents=True)
        self.root=self.project/'results_slide_prior_informed_em';self.root.mkdir()
        self.record=self.project/'workflows'/('slider_prior_informed_migration_'+m.TAG)
        self.arcroot=self.root/'archive'/('fixed_initialization_'+m.TAG)
        self.arcbranch=self.project/'workflows'/('slider_prior_informed_fixed_archive_'+m.TAG)
        shutil.copytree(BASE,self.branch/'code')
        shutil.copyfile(HELD/'minibatch.py',self.branch/'code/minibatch.py')
        shutil.copyfile(HELD/'updated_SHA256SUMS',self.branch/'code/SHA256SUMS')
        for name in ('source_model.rds','source_priors.csv'):(self.branch/name).write_bytes(name.encode())
        self.cfg=dict(schema=1,source=str(self.project),branch=str(self.branch),source_iteration=-1,
          poll_minutes=1,rho=.8,passes=10,batch_size=300,full_steps=0,seed=20261116,workers=298,
          id=hashlib.sha256(str(self.branch).encode()).hexdigest()[:6],
          bundle_sha256=m.sha(self.branch/'code/SHA256SUMS'),
          source_model_sha256=m.sha(self.branch/'source_model.rds'),source_priors_sha256=m.sha(self.branch/'source_priors.csv'))
        mb.atomic(self.branch/'config.json',self.cfg)
        mb.writecsv(self.branch/'progress.csv',[dict(stage=0)])
        mb.writecsv(self.branch/'stages.csv',[dict(stage=i+1,phase='bootstrap' if i==0 else 'minibatch') for i in range(611)])
        mb.writecsv(self.branch/'genes.csv',[dict(gene=g) for g in ('T','G1','G2','G3')])
        frozen=['config.json','source_model.rds','source_priors.csv','stages.csv','genes.csv']
        mb.atomic(self.branch/'frozen_inputs.json',{f:m.sha(self.branch/f) for f in frozen})
        d=self.root/'iteration_000/batches/batch_001';d.mkdir(parents=True)
        mb.atomic(self.root/'iteration_000/ONLINE_OWNER.json',dict(workflow_id=self.cfg['id']))
        (d/'input.rds').write_bytes(b'fixed52');(d/'priors.csv').write_bytes(b'prior52')
        (self.root/'iteration_000/results').mkdir()
        output=self.root/'iteration_000/results/T.rds';output.write_bytes(b'old completed fit')
        success=d/'success/T.csv';summary=d/'summaries/T.rds';summary.parent.mkdir();summary.write_bytes(b'counts')
        mb.writecsv(success,[dict(gene='T',result_md5=hashlib.md5(output.read_bytes()).hexdigest(),result_path=str(output))])
        mb.atomic(d/'receipts/T.json',dict(gene='T',input_sha256=mb.sha(d/'input.rds'),
          files={str(output):dict(stamp=mb.stamp(output)),'success/T.csv':dict(stamp=mb.stamp(success)),
                 'summaries/T.rds':dict(stamp=mb.stamp(summary))}))
        # An uncertified but saved fit is archived, never silently counted as reusable.
        (self.root/'iteration_000/results/G1.rds').write_bytes(b'unreceipted fit')
        (self.root/'prior_history.csv').write_bytes(b'old history')
        # Real runs publish this file alongside iteration_000. It is not a scan.
        self.summary_bytes=b'iteration,status\n0,running\n'
        (self.root/'iteration_summary.csv').write_bytes(self.summary_bytes)
        (self.branch/'r_library/pkg').mkdir(parents=True);(self.branch/'r_library/pkg/DESCRIPTION').write_bytes(b'old library')
        other=self.project/'results_slide_prior_em';other.mkdir();(other/'sentinel').write_bytes(b'untouched')
        self.rows=[dict(job='100',name=mb.names(self.cfg)[0],state='PENDING'),
                   dict(job='101_1',name=mb.names(self.cfg)[1],state='RUNNING'),
                   dict(job='9',name='slide_online_c_other',state='PENDING',reason='JobHeldUser')]
        self.cancelled=[]
    def tearDown(self):self.temp.cleanup()
    def cancel(self,ids):
        self.cancelled.extend(ids);self.rows=[r for r in self.rows if r['job'] not in ids]
    @contextlib.contextmanager
    def mocks(self):
        with patch.object(m,'module',return_value=mb),patch.object(m,'migration_lock',side_effect=unlocked),\
             patch.object(mb,'lock',side_effect=unlocked),patch.object(mb,'launch') as launch:
            yield launch
    def install(self):m.install(self.project,queue_reader=lambda:self.rows,cancel=self.cancel,sleep=lambda s:None)
    def check_installed(self):
        self.assertEqual(set(self.cancelled),{'100','101_1'})
        self.assertEqual([r['job'] for r in self.rows],['9'])
        self.assertEqual((self.arcroot/'iteration_000/results/T.rds').read_bytes(),b'old completed fit')
        self.assertEqual((self.arcroot/'iteration_000/results/G1.rds').read_bytes(),b'unreceipted fit')
        self.assertEqual((self.arcroot/'iteration_summary.csv').read_bytes(),self.summary_bytes)
        self.assertFalse((self.root/'iteration_000').exists())
        self.assertEqual((self.project/'results_slide_prior_em/sentinel').read_bytes(),b'untouched')
        self.assertEqual(m.read(self.arcbranch/'config.json'),self.cfg)
        cfg=m.read(self.branch/'config.json');self.assertEqual(cfg['mode'],'online_from_zero')
        self.assertEqual((cfg['rho'],cfg['poll_seconds'],cfg['passes']),(.8,60,10))
        seed=mb.csvrows(self.branch/'cold_seed.csv');self.assertEqual([r['gene'] for r in seed],['T'])
        self.assertTrue(Path(seed[0]['path']).exists());self.assertTrue(Path(seed[0]['priors']).exists())
        mb.verify_code(self.branch/'code')
    def test_full_migration_and_repeat(self):
        with self.mocks() as launch:
            self.install();self.check_installed();self.install();self.check_installed()
            self.assertEqual(launch.call_count,2) # launch itself suppresses duplicate active jobs
    def test_interrupted_archive_resumes(self):
        original=m.os.rename;calls=[]
        def interrupted(src,dst):
            original(src,dst);calls.append(src)
            if len(calls)==1:raise RuntimeError('simulated crash after rename')
        with self.mocks():
            with patch.object(m.os,'rename',side_effect=interrupted):
                with self.assertRaisesRegex(RuntimeError,'simulated'):self.install()
            self.install();self.check_installed()
    def test_interrupted_install_resumes(self):
        original=m.copy_file;calls=[]
        def interrupted(src,dst):
            original(src,dst);calls.append(dst)
            if len(calls)==3:raise RuntimeError('simulated crash after copy')
        with self.mocks():
            with patch.object(m,'copy_file',side_effect=interrupted):
                with self.assertRaisesRegex(RuntimeError,'simulated'):self.install()
            self.install();self.check_installed()
    def test_committed_or_ambiguous_state_refused_before_cancellation(self):
        with self.mocks():
            mb.writecsv(self.branch/'progress.csv',[dict(stage=1)])
            with self.assertRaisesRegex(RuntimeError,'already committed'):self.install()
            self.assertFalse(self.cancelled)
            mb.writecsv(self.branch/'progress.csv',[dict(stage=0)])
            mb.atomic(self.branch/'pending_submission.json',{})
            with self.assertRaisesRegex(RuntimeError,'pending_submission'):self.install()
            self.assertFalse(self.cancelled)
    def test_foreign_code_refused(self):
        (self.branch/'code/engine.R').write_text('changed')
        with self.mocks():
            with self.assertRaisesRegex(RuntimeError,'Changed'):self.install()
            self.assertFalse(self.cancelled)
    def test_unexpected_move_refused(self):
        src=self.project/'results_slide_prior_em';dst=self.project/'wrong_archive'
        with self.assertRaisesRegex(RuntimeError,'Unexpected archive move'):
            m.execute_moves(self.project,[dict(source=str(src),destination=str(dst))])
        self.assertTrue((src/'sentinel').exists())
    def test_iteration_summary_file_is_not_an_iteration(self):
        self.assertEqual(m.preflight(self.project,mb),self.cfg)
        self.assertEqual((self.root/'iteration_summary.csv').read_bytes(),self.summary_bytes)
        self.assertFalse(self.cancelled)
    def test_later_iteration_directory_still_blocks(self):
        (self.root/'iteration_001').mkdir()
        with self.mocks():
            with self.assertRaisesRegex(RuntimeError,'Another iteration already exists'):self.install()
        self.assertFalse(self.cancelled)
        self.assertTrue((self.root/'iteration_000/results/T.rds').exists())

if __name__=='__main__':unittest.main()

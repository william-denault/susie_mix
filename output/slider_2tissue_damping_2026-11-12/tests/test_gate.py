import contextlib,os,sys,tempfile,unittest
from pathlib import Path
from unittest import mock
HERE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(HERE));sys.path.insert(0,str(HERE/'runtime'))
import upgrade,minibatch as mb

@contextlib.contextmanager
def unlocked(*args):yield

class GateTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name)/'root';self.root.mkdir()
        self.here=Path(self.tmp.name)/'bundle';self.here.mkdir()
        (self.here/'SHA256SUMS').write_bytes(b'')
        mb.atomic(self.here/'launch.json',dict(gate='10',watchdog='11'))
        mb.atomic(self.root/'config.json',dict(id='two_tissue_20261112'))
        self.ctl,self.worker=mb.names(mb.read(self.root/'config.json'))
    def tearDown(self):self.tmp.cleanup()
    def test_identity_rejects_gene_jobs_and_other_projects(self):
        good=dict(JobName=self.ctl,UserId='test(1)',WorkDir=str(self.root),Command=str(self.root/'code/controller_job'))
        with mock.patch.dict(os.environ,USER='test'):
            upgrade.identity(good,self.root,mb)
            for field,value in (('JobName',self.worker),('WorkDir','/different'),('UserId','someone(2)')):
                wrong=dict(good);wrong[field]=value
                with self.assertRaises(RuntimeError):upgrade.identity(wrong,self.root,mb)
    def test_gate_holds_controller_drains_then_installs_without_cancelling(self):
        events=[]
        def action(what,job):events.append((what,job))
        def details(job):
            if job=='11':return dict(JobName='slide_damp2_recover',UserId='test(1)',WorkDir=str(self.here),
                Command=str(self.here/'recover_job'),Dependency='afterany:10')
            return dict(JobName=self.ctl,UserId='test(1)',WorkDir=str(self.root),
                Command=str(self.root/'code/controller_job'),JobState='PENDING',Priority='0' if events else '1')
        def install(*args):events.append(('install',''))
        with mock.patch.object(upgrade,'HERE',self.here),mock.patch.object(upgrade,'runtime',return_value=mb), \
             mock.patch.object(upgrade,'validate_baseline'),mock.patch.object(upgrade,'details',side_effect=details), \
             mock.patch.object(upgrade,'control_action',side_effect=action), \
             mock.patch.object(upgrade,'drained',side_effect=[False,True]), \
             mock.patch.object(upgrade,'install',side_effect=install),mock.patch.object(upgrade,'recover') as recover, \
             mock.patch.object(mb,'lock',unlocked),mock.patch.object(mb,'queue',return_value=[dict(job='12',name=self.ctl,state='PENDING')]), \
             mock.patch.object(upgrade.time,'sleep'),mock.patch.dict(os.environ,USER='test',SLURM_JOB_ID='10'):
            upgrade.gate(self.root)
        self.assertEqual(events,[('hold','12'),('install','')]);recover.assert_called_once()
    def test_recovery_replays_install_before_release(self):
        state=upgrade.state_dir(self.root);state.mkdir(parents=True)
        mb.atomic(state/'PLAN.json',{})
        events=[]
        with mock.patch.object(upgrade,'install',side_effect=lambda *a:events.append('install')), \
             mock.patch.object(upgrade,'release',side_effect=lambda *a:events.append('release')):
            upgrade.recover(self.root,mb)
        self.assertEqual(events,['install','release'])

if __name__=='__main__':unittest.main()

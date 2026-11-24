import contextlib
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch

BUNDLE=Path(__file__).resolve().parents[1]
BASE=BUNDLE.parent/'slider_l1_susie_resume_midway3_2026-11-19'
sys.path.insert(0,str(BUNDLE))
import repair as r
spec=importlib.util.spec_from_file_location('existing_repair_support',str(BASE/'repair_support.py'))
existing=importlib.util.module_from_spec(spec)
spec.loader.exec_module(existing)

@contextlib.contextmanager
def unlocked(path):yield

class PatchTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(prefix='l1-launch-fix-')
        self.root=Path(self.temp.name).resolve()/'run';self.root.mkdir()
        self.code=self.root/r.CODE
        self.code.mkdir(parents=True)
        for line in (BASE/'SHA256SUMS').read_text().splitlines():
            _,name=line.split('  ',1);dest=self.code/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(str(BASE/name),str(dest))
        shutil.copyfile(str(BASE/'SHA256SUMS'),str(self.code/'SHA256SUMS'))
        r.write(self.root/'config.json',r.encode(dict(root=str(self.root),id='fixture')))
        r.write(self.root/'CONFIG_SHA256',(r.sha(self.root/'config.json')+'\n').encode())
        r.write(self.root/'code/SHA256SUMS',b'baseline manifest identity')
        r.write(self.code/'install_state.json',r.encode(dict(config_sha256=r.sha(self.root/'config.json'),baseline_manifest_sha256=r.sha(self.root/'code/SHA256SUMS'))))
        r.write(self.code/'INSTALL_DONE.json',r.encode(dict(state_sha256=r.sha(self.code/'install_state.json'),code_sha256=r.sha(self.code/'SHA256SUMS'),execution_sha256=r.sha(self.code/'EXECUTION_SHA256SUMS'))))
        for name in ('genes/gene_000001/completed.json','genes/gene_000001/checkpoint.rds','full_susie_resume_failures.json','jobs/environment.json'):
            r.write(self.root/name,b'preserve '+name.encode())
        self.queue='';self.error=False;self.commands=[]
        def command(args,**kwargs):
            self.commands.append(args)
            return SimpleNamespace(returncode=int(self.error),stdout=self.queue,stderr='query failed' if self.error else '')
        self.patches=[patch.object(r,'lock',side_effect=unlocked),patch.object(r.subprocess,'run',side_effect=command),patch.dict(os.environ,{'USER':'test'})]
        for p in self.patches:p.start()
    def tearDown(self):
        for p in reversed(self.patches):p.stop()
        self.temp.cleanup()
    def test_patch_changes_only_launcher_manifests_and_receipt(self):
        before={p:p.read_bytes() for p in self.root.rglob('*') if p.is_file()}
        baseline_api=SimpleNamespace(read=r.read,digest=r.sha)
        state_before=existing.validate_install(self.root,self.code,baseline_api)
        r.apply(self.root)
        changed={p.relative_to(self.code).as_posix() for p,data in before.items() if p.read_bytes()!=data}
        self.assertEqual(changed,{'job.sh','SHA256SUMS','EXECUTION_SHA256SUMS','INSTALL_DONE.json'})
        r.verify(self.code,self.code/'SHA256SUMS')
        self.assertTrue((self.code/r.FIX/'DONE.json').exists())
        self.assertEqual((self.code/r.FIX/'before/job.sh').read_bytes(),before[self.code/'job.sh'])
        self.assertEqual(state_before,existing.validate_install(self.root,self.code,baseline_api))
    def test_repeated_patch_with_running_fixed_job_is_noop(self):
        r.apply(self.root);before={p:p.read_bytes() for p in self.root.rglob('*') if p.is_file()}
        self.queue='l1_fixture_newjob|RUNNING\n';r.apply(self.root)
        self.assertEqual(before,{p:p.read_bytes() for p in self.root.rglob('*') if p.is_file()})
    def test_active_jobs_block_first_patch(self):
        self.queue='l1_fixture_oldjob|PENDING\n'
        with self.assertRaisesRegex(RuntimeError,'active jobs'):r.apply(self.root)
        self.assertFalse((self.code/r.FIX).exists())
    def test_queue_error_blocks_first_patch(self):
        self.error=True
        with self.assertRaisesRegex(RuntimeError,'Cannot verify queue'):r.apply(self.root)
        self.assertFalse((self.code/r.FIX).exists())
    def test_unrelated_user_jobs_do_not_block(self):
        self.queue='unrelated_job|RUNNING\n';r.apply(self.root)
    def test_corrupted_runtime_is_refused(self):
        (self.code/'runtime.py').write_text('different')
        with self.assertRaisesRegex(RuntimeError,'Changed/missing'):r.apply(self.root)
        self.assertFalse((self.code/r.FIX).exists())
    def test_interrupted_updates_resume(self):
        for name in r.FILES:
            with self.assertRaisesRegex(RuntimeError,'Injected interruption'):r.apply(self.root,interrupt_after=name)
        r.apply(self.root);r.verify(self.code,self.code/'SHA256SUMS')
    def test_changed_backup_is_refused(self):
        with self.assertRaisesRegex(RuntimeError,'Injected interruption'):r.apply(self.root,interrupt_after='job.sh')
        (self.code/r.FIX/'before/job.sh').write_text('changed')
        with self.assertRaisesRegex(RuntimeError,'backup changed'):r.apply(self.root)

if __name__=='__main__':unittest.main(verbosity=2)

from pathlib import Path
import shutil

root = Path(__file__).resolve().parents[1]
dest = root/'recovery/slider_online_rho08_026_030_2026-11-15'
def edit(name, pairs):
    path=dest/name; data=path.read_text()
    for before,after in pairs:
        assert before in data, (name,before)
        data=data.replace(before,after)
    path.write_bytes(data.encode())

edit('upgrade.py', [
    ('import replan', 'import replan\nimport cleanup_first'),
    ("TAG='taper_025_030_2026-11-10'", "TAG='rho08_026_030_2026-11-15'"),
    ('passes=16,batches=61,full_steps=8', 'passes=11,batches=61,full_steps=5'),
    ("get('tag')!='extend_024_038_2026-11-09'", "get('tag')!='taper_025_030_2026-11-10'"),
    ("print('Installed: finish 024 unchanged; 025..026 online 61 batches/rho=0.8; 027 rho=0.5; 028 rho=0.3; full 029..030.',flush=True)",
     "print('Installed: finish 025 unchanged; 026..030 online, 61 batches per iteration, rho=0.8; stop after 030.',flush=True)"),
    ("slide_taper_recover", "slide_rho08_recover"),
    ("('slide_extend_gate','slide_extend_recover')", "('slide_extend_gate','slide_extend_recover','slide_taper_gate','slide_taper_recover')"),
    ('            install(branch,mb)\n        finally:', '            cleanup_first.ensure(branch, mb, HERE)\n            install(branch,mb)\n        finally:'),
])
edit('gate_job', [('slide_taper_gate', 'slide_rho08_gate')])
edit('recover_job', [('slide_taper_recover', 'slide_rho08_recover')])
edit('build_bundle.py', [
    ('slider_online_taper_025_030_2026-11-10', 'slider_online_rho08_026_030_2026-11-15'),
    ('slider_online_taper_025_030_rcc_2026-11-10.zip', 'slider_online_rho08_026_030_rcc_2026-11-15.zip')])

edit('tests/test_upgrade.py', [
    ('transition_taper_', 'transition_rho08_'),
    ("ROOT/'output/slider_online_extend_024_038_2026-11-09/runtime'", "ROOT/'output/slider_online_taper_025_030_2026-11-10/runtime'"),
    ('passes=16,batches=61,full_steps=8', 'passes=11,batches=61,full_steps=5'),
    ("schedule_change=dict(tag='extend_024_038_2026-11-09',start_iteration=24)", "schedule_change=dict(tag='taper_025_030_2026-11-10',start_iteration=26)"),
    ('stage\\n117\\n', 'stage\\n196\\n'),
    ('stage,genes\\n117,18263\\n', 'stage,genes\\n196,18263\\n'),
    ("slide_taper_recover", "slide_rho08_recover"),
    ('range(15,25)', 'range(15,26)'),
    ("patch.object(upgrade,'inspect_checkpoint',side_effect=self.inspect),", "patch.object(upgrade,'inspect_checkpoint',side_effect=self.inspect), \\\n+             patch.object(upgrade.cleanup_first,'ensure'),"),
    ("        self.mb.writecsv(self.branch/'stages.csv',plan)",
     "        for i in (29,30):\n            for batch,genes in enumerate(self.mb.balanced(self.genes,61,cfg['seed']+i-14),1):\n                path='plan/extend_024_038_2026-11-09/iteration_%03d_batch_%02d.txt'%(i,batch)\n                s.write(self.branch/path,('\\n'.join(genes)+'\\n').encode())\n        self.mb.writecsv(self.branch/'stages.csv',plan)"),
    ("self.mb.csvrows(self.branch/'stages.csv')),400", "self.mb.csvrows(self.branch/'stages.csv')),520"),
    ('test_controller_stops_at_400_not_708', 'test_controller_stops_at_520_not_400'),
    ('for progress in (398,399,400)', 'for progress in (518,519,520)'),
    ('min(progress,399)', 'min(progress,519)'),
    ('stage\\n400\\n', 'stage\\n520\\n'),
    ('if progress==398:', 'if progress==518:'),
    ("['stages'],400", "['stages'],520"),
    ('self.assertEqual(len(new),400)', 'self.assertEqual(len(new),520)'),
    ("(cfg['passes'],cfg['full_steps']),(11,5)", "(cfg['passes'],cfg['full_steps']),(13,3)"),
    ('((25,.8),(26,.8),(27,.5),(28,.3),(29,1.),(30,1.))', '((25,.8),(26,.8),(27,.8),(28,.8),(29,.8),(30,.8))'),
    ('61 if i<=28 else 1', '61'),
    ("self.assertEqual(set(files),{'plan/taper_025_030_2026-11-10/iteration_029_full.txt','plan/taper_025_030_2026-11-10/iteration_030_full.txt'})", "self.assertEqual(files,{})"),
    ('for stage in (154,180,215)', 'for stage in (196,197,215)'),
])
# This update reuses all frozen plan files, so the old new-file-write test is
# replaced by a missing-original-plan refusal test.
path=dest/'tests/test_upgrade.py';data=path.read_text()
start=data.index('    def test_new_plan_write_interruption_')
end=data.index('    def test_controller_stops_',start)
data=data[:start]+'''    def test_missing_original_online_plan_refused(self):
        self.inspect(self.branch,self.state)
        (self.branch/'plan/extend_024_038_2026-11-09/iteration_029_batch_01.txt').unlink()
        with self.assertRaisesRegex(RuntimeError,'Missing/changed original'):
            upgrade.replan.prepare(self.branch,self.mb,self.state)

'''+data[end:]
path.write_bytes(data.encode())

cleanup=root/'recovery/slider_2tissue_quota_monitor_2026-11-13/cleanup_update'
shutil.copytree(cleanup,dest/'cleanup',ignore=shutil.ignore_patterns('__pycache__'))

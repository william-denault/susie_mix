"""Additional real-fit checks against a completed tiny synthetic fixture."""
import contextlib,os,shutil,subprocess,sys
from pathlib import Path
HERE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(HERE/'runtime'))
import run,minibatch as mb
project=Path(os.environ['TWO_TEST_PROJECT']).resolve()
if project.parent.name!='tmp' or not project.name.startswith('two_mb_real_'):
    raise RuntimeError('This test accepts only the synthetic tmp/two_mb_real_* fixture')
for p in (HERE/'runtime').rglob('*'):
    if p.is_file() and '__pycache__' not in p.parts:
        q=project/'code'/p.relative_to(HERE/'runtime');q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(str(p),str(q))
RSCRIPT=os.environ.get('TWO_TEST_RSCRIPT','Rscript')
def rrun(root,mode,*args):
    code='.libPaths(c("tmp/slider_prior_impl/library",.libPaths())); source("'+(root/'code/engine.R').as_posix()+'")'
    subprocess.check_call([RSCRIPT,'--vanilla','-e',code,mode,str(root)]+list(map(str,args)))
@contextlib.contextmanager
def unlocked(*args):yield
run.rrun=rrun;mb.lock=unlocked
s=mb.read(project/'state.json');a=s['arms'][2]
def execute(number,warm):
    d=project/'evaluations'/('eval_%05d'%number)
    ev=dict(stage=number,directory=str(d),name=a['name'],tissue=a['tissue'],grid=a['grid'],weights=a['weights'],
        genes=['T'],kind='fit',phase='e0',warm=warm,warm_paths={},rho=.25)
    run.prepare_input(project,ev)
    td=project/'tasks'/('task_%06d'%number)
    task=dict(directory=str(td),stage=number,stage_dir=str(d),genes=['T'],input_sha256=mb.sha(d/'input.rds'))
    mb.atomic(td/'task.json',task);run.worker(project,td/'task.json',1);rrun(project,'collect',d)
    return mb.csvrows(d/'audit.csv')[0]
r=execute(9000,'');assert r['fit_reused']=='FALSE' and int(r['niter'])>0
try:execute(9001,s['arms'][0]['warm'])
except subprocess.CalledProcessError:pass
else:raise AssertionError('Cross-arm/cross-grid warm start was accepted')
assert not (project/'evaluations/eval_09001/results/T.rds').exists()
run.publish(project,s)
rows=mb.csvrows(project/'evaluation_history.csv')
assert all('max_undamped_mapping_change' in r for r in rows)
print('PASS: real wide-grid cold fit, foreign-arm/grid rejection, and updated history publication.')

"""Create the isolated project, capture a drained source, then submit preparation."""
import hashlib,json,os,shutil,subprocess,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'code'))
import minibatch as mb
import experiment as ex
import run
DEST=run.DEST

def setup():
    mb.verify_code(HERE/'code')
    DEST.mkdir(exist_ok=True)
    with mb.lock(DEST/'.setup.lock'),mb.wait_for_scheduler():
        owner=DEST/'PROJECT.json'
        if not owner.exists():
            if any(p.name!='.setup.lock' for p in DEST.iterdir()):
                raise RuntimeError('Destination is not empty and has no experiment ownership marker')
            mb.atomic(owner,dict(workflow='slider_2tissue_2026-11-12',source=str(run.SOURCE)))
        if mb.read(owner).get('workflow')!='slider_2tissue_2026-11-12':raise RuntimeError('Foreign experiment folder')
        code=DEST/'code'
        if not code.exists():
            stage=DEST/'code.next';stage.mkdir(exist_ok=True)
            for src in (HERE/'code').rglob('*'):
                if src.is_file() and '__pycache__' not in src.parts:
                    dst=stage/src.relative_to(HERE/'code');dst.parent.mkdir(parents=True,exist_ok=True)
                    shutil.copyfile(str(src),str(dst))
            mb.verify_code(stage);os.rename(str(stage),str(code))
        if (code/'SHA256SUMS').read_bytes()!=(HERE/'code/SHA256SUMS').read_bytes():
            raise RuntimeError('Destination contains a different workflow; nothing overwritten')
        mb.verify_code(code)
        cfg=dict(id='two_tissue_20261112',workers=298,source=str(DEST),
          max_cycles=30,max_evaluations=120,weight_tol=1e-5,bound_tol_per_gene=1e-6,
          algorithm='full_cohort_SQUAREM_method3_variational_bound_safeguard',
          source_branch=str(run.SOURCE),tissues=['Kidney','Blood','Muscle'],
          study_A=['Kidney','Blood'],study_B=['Kidney','Muscle'])
        if (DEST/'config.json').exists() and mb.read(DEST/'config.json')!=cfg:
            raise RuntimeError('Frozen experiment configuration changed')
        mb.atomic(DEST/'config.json',cfg)
        if (DEST/'state.json').exists():
            run.launch(DEST)
            print('Existing initialized experiments reused; no setup files or fits rewritten.')
            return
        run.assert_paused(DEST,mb.queue())
        for folder in ('logs','tasks','seed','cache','evaluations','experiments'):(DEST/folder).mkdir(exist_ok=True)
        run.rrun(DEST,'capture',run.SOURCE)
        oldcfg=mb.read(run.SOURCE/'config.json');rel=oldcfg.get('runtime_order_file')
        if rel and not (DEST/'runtime_seconds.json').exists():
            p=Path(rel)
            if p.is_absolute() or '..' in p.parts:raise RuntimeError('Invalid source runtime-order path')
            records=mb.csvrows(run.SOURCE/p)
            times={r['gene']:float(r['seconds']) for r in records}
            if any(v<0 or not __import__('math').isfinite(v) for v in times.values()):raise RuntimeError('Invalid runtime estimates')
            mb.atomic(DEST/'runtime_seconds.json',times)
            shutil.copyfile(str(run.SOURCE/p),str(DEST/'seed/source_runtime_order.csv'))
        subprocess.check_call(['Rscript','--vanilla',str(code/'preflight.R'),str(DEST)])
        run.rrun(DEST,'expression')
        if not (DEST/'state.json').exists():
            subprocess.check_call(['Rscript','--vanilla',str(code/'initialize.R'),str(DEST)])
            arms=mb.read(DEST/'seed/arms.json')
            state=ex.initialize(arms)
            genes=[r['gene'] for r in mb.csvrows(DEST/'seed/genes.csv')]
            prep=dict(stage=0,kind='prepare',phase='prepare',name='cached_inputs',tissue='',
              genes=genes,grid=[],weights=[],warm='',directory=str(DEST/'cache/prepared'))
            mb.atomic(DEST/'preparation.json',prep);mb.atomic(DEST/'state.json',state)
        run.launch(DEST)
        print('New experiment project:',DEST)
        print('Original EM remains held; no old results or prior updates changed.')

if __name__=='__main__':setup()

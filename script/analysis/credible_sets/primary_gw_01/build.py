"""From project root, pass a new ZIP name. Only aggregate data and verified code enter the archive."""
from pathlib import Path
from zipfile import ZipFile,ZipInfo,ZIP_DEFLATED
import sys,csv,io,hashlib
src=Path(__file__).parent
project=Path('summary/analysis')
prefix='primary_gw_01/'
frame=project/'primary_gw_frame_01'
prev=project/'cyp_stability_v2_66213724_66197922_01/cyp_stability_v2.zip'
ref=project/'cyp_stability_v2_66277124'
sha=lambda v:hashlib.sha256(v).hexdigest()
assert __debug__ and sha(prev.read_bytes())=='b9c0f446ff18d17bfd8f14007e3dedfc2e84d73d2379fe79d8d9cae72e79c36b'
def files():
    out={}
    for f in ['helpers.R','slider_em_utils.R','models.R','vendor/susieR_0.14.2.tar.gz']:
        with ZipFile(prev) as z:out[f]=z.read('cyp_stability_v2/'+f)
    for name in ['plan.py','signals.R','experiment.R','run.R','collect.py','test.R','README.md','test_collect.py']:
        out[name]=(src/name).read_text(encoding='utf8').encode()
    for name in ['slurm.sh','submit.sh','launch.py']:
        out[name]=(Path('job/analysis/primary_gw_01')/name).read_text(encoding='utf8').encode()
    for name in ['frame.csv','counts.csv','cross_tab.csv','source_sha256.csv']:
        out[name]=(frame/name).read_bytes()
        assert sha(out[name]) in (frame/'SHA256SUMS').read_text()
    with ZipFile(ref/'review.zip') as z:
        for name in ('inputs.csv','fits.csv'):
            assert z.read(ref.name+'/'+name)==(ref/name).read_bytes()
    out['frozen.csv']=(ref/'inputs.csv').read_bytes()
    data=[r for r in csv.DictReader((ref/'fits.csv').open()) if r['stage']=='extended' and
          r['prior'] in ('npmle','unimodal') and r['model'] in ('full','primary_fixed','primary_only','all_fixed')]
    assert len(data)==24
    x=io.StringIO()
    w=csv.DictWriter(x,fieldnames='gene tissue prior model primary_pip secondary_pip n_cs s_cs_size'.split(),
                     extrasaction='ignore',lineterminator='\n')
    w.writeheader();w.writerows(data)
    out['benchmark.csv']=x.getvalue().encode()
    out['SHA256SUMS']=''.join(sha(v)+'  '+prefix+k+'\n' for k,v in sorted(out.items())).encode()
    return out

if __name__=='__main__':
    release=files()
    dst=Path(sys.argv[1])
    dst.parent.mkdir(parents=True,exist_ok=True)
    with ZipFile(dst,'x') as z:
        for k,v in sorted(release.items()):
            meta=ZipInfo(prefix+k,(2026,12,29,0,0,0))
            meta.compress_type=ZIP_DEFLATED
            meta.external_attr=(0o100700 if k.endswith('.sh') else 0o100600)<<16
            z.writestr(meta,v)
    with ZipFile(dst) as z:
        assert z.testzip() is None and all(z.read(prefix+k)==v for k,v in release.items())
    print(dst,sha(dst.read_bytes()),dst.stat().st_size)


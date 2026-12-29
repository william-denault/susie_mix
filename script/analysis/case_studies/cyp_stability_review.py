"""Compare archived and extended cold fits in the cyp_stability_v2 aggregate export."""
import argparse
import hashlib
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

BASE = Path("summary/analysis")
RELEASE = BASE / "cyp_stability_v2_66213724_66197922_01/cyp_stability_v2.zip"
K = ["gene","tissue","prior","model"]
T = K + ["stage"]


def read_run(source, job):
    with ZipFile(source) as z:
        prefix = "cyp_stability_v2_" + job + "/"
        names = "fits paired components filters tags unfiltered inputs".split()
        assert not z.testzip() and len(z.namelist()) == 9
        assert z.read(prefix+"COMPLETE").decode().strip() == job
        assert z.read(prefix+"provenance.txt").strip()
        frames = {k:pd.read_csv(io.BytesIO(z.read(prefix+k+".csv"))) for k in names}
    return frames


def inputs_ok(data):
    with ZipFile(RELEASE) as z:
        prefix = "cyp_stability_v2/"
        expected = pd.read_csv(io.BytesIO(z.read(prefix+"reference_inputs.csv"))).set_index("source").md5.to_dict()
        expected["release"] = hashlib.md5(z.read(prefix+"SHA256SUMS")).hexdigest()
        assert data["inputs"].set_index("source").md5.to_dict()==expected
        saved = pd.read_csv(io.BytesIO(z.read(prefix+"reference_fits.csv"))).set_index(K).sort_index()
    f = data["fits"]
    check = f[f.stage.isin(["replay","workhorse"])].set_index(K).sort_index()
    assert len(check)==49 and check.index.equals(saved.index) and (check.max_replay_error<1e-6).all()
    for key in ["n","markers","primary_pip","secondary_pip","partner_pip","ell","elbo","n_cs","iterations"]:
        np.testing.assert_allclose(check[key],saved[key],rtol=0,atol=1e-6,equal_nan=True)
    assert (f.loc[f.stage.isin(["extended","no_null_check"]),"cap"]==1000).all()
    assert (f.loc[~f.stage.isin(["extended","no_null_check"]),"cap"]==100).all()


def compare(data):
    f,c,p,g,z = [data[k] for k in ["fits","components","paired","tags","filters"]]
    assert [len(x) for x in (f,p,g,z)]==[104,46,496,416]
    for frame,key in [(f,T),(p,K),(g,T+["tag"]),(z,T+["filter"]),(c,T+["cs"])]:
        assert not frame.duplicated(key).any()
    assert (f.iterations<=f.cap).all()
    assert set(f.loc[f.prior=="standalone","stage"])=={"workhorse","matched","extended","no_null_check"}
    for key in ("primary","secondary"):
        sub = g[g.tag==key].set_index(T).sort_index()
        check = f.set_index(T).sort_index()
        assert sub.index.equals(check.index) and (sub.n0+sub.n1+sub.n2==check.n).all()
        np.testing.assert_allclose(sub.pip,check[key+"_pip"],atol=1e-10)
    for k in ["n_cs","s_tag","distinct_tags"]:
        assert z[z["filter"]=="native"].set_index(T)[k].sort_index().equals(f.set_index(T)[k].sort_index())
    retained = c[c.hp].copy()
    groups = retained.groupby(T)
    assert (retained.purity>.5).all()
    assert (groups.size().reindex(f.set_index(T).index,fill_value=0).values==f.n_cs).all()
    def cs_members(s):
        return tuple(sorted(tuple(sorted(ids.split(";"))) for ids in s))
    def get_stage(stage):
        a=f[(f.stage==stage)&(f.prior!="standalone")].set_index(T).copy()
        a["members"]=groups.members.apply(cs_members).reindex(a.index)
        a["leads"]=groups.lead.apply(lambda x:tuple(sorted(x))).reindex(a.index)
        a["s_members"]=retained[retained.secondary_tag & ~retained.primary_tag].groupby(T).members.apply(cs_members).reindex(a.index)
        return a.reset_index("stage",drop=True).sort_index()
    low, high = get_stage("replay"), get_stage("extended")
    p=p.set_index(K).sort_index()
    assert p.index.equals(low.index) and p.index.equals(high.index)
    for frame,suffix in [(low,"_replay"),(high,"_extended")]:
        for k in ["converged","n_cs","iterations","distinct_tags","s_tag","primary_pip","secondary_pip","s_cs_size"]:
            pd.testing.assert_series_equal(frame[k],p[k+suffix],check_names=False,check_dtype=False)
    for k in ["n","markers","primary_free","secondary_free","ld_size","tol"]:
        assert low[k].equals(high[k])
    for k in ["members","leads","s_members"]:
        p[k+"_changed"] = ~(low[k].eq(high[k]) | (low[k].isna() & high[k].isna()))
    for k in ["n_cs","primary_pip","secondary_pip","elbo","ell"]:
        p[k+"_change"]=high[k]-low[k]
    for k in ["checked_native","common_dosage"]:
        check = z[z["filter"]==k].set_index(T)
        p[k+"_cs"]=check.xs("extended",level="stage").n_cs
        p[k+"_s"]=check.xs("extended",level="stage").s_tag
    return p.reset_index()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("job",type=int,help="RCC cyp_stability_v2 job ID")
    parser.add_argument("run",type=int,help="new numeric output suffix")
    opt=parser.parse_args()
    path=BASE/f"cyp_stability_v2_{opt.job}/review.zip"
    out=BASE/f"cyp_stability_review_{opt.job}_{opt.run:02d}"
    data=read_run(path,str(opt.job))
    inputs_ok(data)
    paired=compare(data)
    f=data["fits"]
    standalone=f[f.prior=="standalone"]
    assert len(standalone)==12
    out.mkdir(exist_ok=False)
    for key,frame in dict(changes=paired,standalone=standalone,
                          extended=f[(f.prior!="standalone")&(f.stage=="extended")],
                          components=data["components"],tags=data["tags"]).items():
        frame.to_csv(out/(key+".csv"),index=False,lineterminator="\n")
    with (out/"SHA256SUMS").open("x",encoding="utf8",newline="\n") as sink:
        for file in [Path(__file__).resolve().relative_to(Path.cwd()),path,RELEASE,*sorted(out.glob("*.csv"))]:
            print(hashlib.sha256(file.read_bytes()).hexdigest(),file.as_posix(),sep="  ",file=sink)
    print("Checked 46 paired comparisons and 12 standalone fits. Wrote",out)


if __name__=="__main__":
    main()

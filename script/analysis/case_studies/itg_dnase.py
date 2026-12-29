"""Read the existing paired DNase annotation release for ITGAD and the highlighted switches."""
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
import gzip
import sys

import pandas as pd
from itg_review import BASE, ID, hashes


def main(analysis, run):
    assert analysis.isdigit() and run.isdigit() and __debug__
    out=BASE/("itg_dnase_65958480_"+run)
    if out.exists(): raise FileExistsError(out)
    src=BASE/("itg_review_65958480_"+analysis)/"highlights.csv"
    switch=BASE/"switch_portal_01/aggregates.csv"
    archive=Path("tissue_dnase.zip")
    pooled=Path("output/slider_followup_inputs/ucsc_hg38/wgEncodeRegDnaseClustered.bed")
    items=[("ITGAD", ID)]
    for r in pd.read_csv(src).itertuples():
        for v in (r.lead_snp,r.add_snp):
            items.append((r.gene,v.rsplit("_",1)[0]))
    for r in pd.read_csv(switch).itertuples():
        items.append((r.gene,r.variantId))
    items=sorted(set(items))
    coords=[(v.split("_")[0],int(v.split("_")[1])) for _,v in items]
    rows=[]
    def match(data, tissue, files, warnings):
        tracks=pd.read_csv(data, sep="\t", names=["chr","lo","hi"],usecols=[0,1,2],header=None)
        by_chr={c:sub for c,sub in tracks.groupby("chr") if c in {i[0] for i in coords}}
        for (gene,v),(c,p) in zip(items,coords):
            b=by_chr[c]
            hit=b[(b.lo<p)&(p<=b.hi)]
            assert len(hit)<=1
            rows.append(dict(tissue=tissue,gene=gene,variant=v,overlap=bool(len(hit)),
                bed_start=hit.lo.item() if len(hit) else None,bed_end=hit.hi.item() if len(hit) else None,
                files=files,files_with_warnings=warnings))
        return len(tracks)
    match(pooled,"Pooled",pooled.name,0)
    with ZipFile(archive) as z:
        manifest=pd.read_csv(z.open("tissue_dnase/tracks/manifest.csv"))
        assert len(manifest)==27 and sum(manifest.status=="ok")==22
        for r in manifest.itertuples():
            if r.status!="ok":
                rows.extend(dict(tissue=r.tissue,gene=g,variant=v,overlap=None) for g,v in items)
                continue
            name="tissue_dnase/tracks/"+r.path
            assert sha256(z.read(name)).hexdigest()==r.sha256
            with gzip.open(z.open(name),"rt") as stream:
                assert match(stream,r.tissue,r.files,r.files_with_warning)==r.intervals
    tab=pd.DataFrame(rows)
    assert len(tab)==len(items)*28 and not tab.duplicated(["variant","tissue","gene"]).any()
    assert tab.overlap.isna().sum()==5*len(items)
    print(tab[tab.overlap.eq(True)].groupby(["gene","variant"]).tissue.agg(list).to_string())
    out.mkdir()
    tab.to_csv(out/"peaks.csv",index=False)
    hashes([Path(__file__).relative_to(Path.cwd()),archive,src,switch,pooled,out/"peaks.csv"]).to_csv(out/"manifest.csv",index=False)


if __name__=="__main__":
    main(*sys.argv[1:])


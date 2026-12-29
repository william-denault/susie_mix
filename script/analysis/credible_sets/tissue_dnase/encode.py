"""Rebuild the adult ENCODE DNase-seq tissue annotations. Python 3.9+.

From susie_mix run python -B script/analysis/credible_sets/tissue_dnase/encode.py
with a fresh destination and optional --lock path/to/released/tracks/sources.csv.
The lock reuses the originally selected public accessions without a new search.
No GTEx genotypes, intervals, donors or study statistics are included in queries.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
from urllib.parse import urlencode
import re
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

PREFERRED = ("https://www.encodeproject.org/metadata/?type=Experiment&assay_title=DNase-seq"
             "&biosample_ontology.classification=tissue&files.assembly=GRCh38"
             "&files.file_type=bed+narrowPeak&status=released"
             "&replicates.library.biosample.life_stage=adult&files.preferred_default=true")
REPORT = ("https://www.encodeproject.org/report/?type=Experiment&assay_title=DNase-seq"
          "&biosample_ontology.classification=tissue&status=released&files.assembly=GRCh38"
          "&files.file_type=bed+narrowPeak&limit=all")
# Exact adult tissue or named subregion within the pooled GTEx tissue group.
# No automatic ontology expansion, cell lines, fetal sources or cell substitutions.
TERMS = {
    "Adipose Tissue": ("omental fat pad", "mesenteric fat pad"),
    "Adrenal Gland": ("adrenal gland",),
    "Blood": ("blood", "whole blood"),
    "Blood Vessel": ("tibial artery",),
    "Brain": ("putamen", "Ammon's horn"),
    "Breast": ("breast epithelium",),
    "Colon": ("transverse colon",),
    "Esophagus": ("esophagus muscularis mucosa", "esophagus squamous epithelium"),
    "Heart": ("heart left ventricle",),
    "Kidney": ("kidney",),
    "Liver": ("right lobe of liver",),
    "Lung": ("upper lobe of left lung", "lower lobe of left lung", "lung"),
    "Muscle": ("gastrocnemius medialis",),
    "Nerve": ("tibial nerve",),
    "Ovary": ("ovary",),
    "Pancreas": ("pancreas",),
    "Pituitary": ("pituitary gland", "pituitary"),
    "Prostate": ("prostate gland",),
    "Salivary Gland": ("salivary gland", "minor salivary gland"),
    "Skin": ("lower leg skin",),
    "Small Intestine": ("small intestine",),
    "Spleen": ("spleen",),
    "Stomach": ("stomach",),
    "Testis": ("testis",),
    "Thyroid": ("thyroid gland",),
    "Uterus": ("uterus",),
    "Vagina": ("vagina",)
}
CHROM = ["chr"+str(i) for i in range(1,23)]+["chrX"]
LENGTHS = dict(zip(CHROM, (248956422,242193529,198295559,190214555,181538259,170805979,
    159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,
    101991189,90338345,83257441,80373285,58617616,64444167,46709983,50818468,156040895)))

def sha(b):
    return hashlib.sha256(b).hexdigest()

def csv_out(path, rows):
    with path.open("x",encoding="utf8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

def metadata(raw,name,url):
    p=raw/name
    if not p.exists():
        with urlopen(url,timeout=90) as f:
            blob=f.read()
        if len(blob)<10000 or b"\t" not in blob[:500]:
            raise ValueError("Not ENCODE metadata")
        p.write_bytes(blob)
    return p.read_bytes()

def choose(raw):
    tab=metadata(raw,"preferred.tsv",PREFERRED)
    report=metadata(raw,"experiments.tsv",REPORT)
    reports=io.StringIO(report.decode("utf8"))
    if REPORT not in reports.readline():
        raise ValueError("Experiment query mismatch")
    exp={r["Accession"]:r for r in csv.DictReader(reports,delimiter="\t")}
    rows=list(csv.DictReader(io.StringIO(tab.decode("utf8")),delimiter="\t"))
    audit=[]
    sources=[]
    missing={}
    for tissue,terms in TERMS.items():
        offers=[]
        for r in rows:
            if r["Biosample term name"] not in terms:
                continue
            e=exp[r["Experiment accession"]]
            donor=re.fullmatch(r"/human-donors/(ENCDO[A-Z0-9]{6})/",r["Donor(s)"])
            checks={
                "wrong assay":r["Assay"]==e["Assay title"]=="DNase-seq",
                "wrong format":r["File format"]=="bed narrowPeak" and r["Output type"]=="peaks",
                "wrong build":r["File assembly"]=="GRCh38",
                "wrong organism":r["Biosample organism"]==e["Organism"]=="Homo sapiens",
                "not adult tissue":r["Biosample type"]==e["Biosample classification"]=="tissue" and e["Life stage"]=="adult",
                "wrong term":e["Biosample term name"]==r["Biosample term name"],
                "unreleased":r["File Status"]==r["File analysis status"]==e["Status"]=="released",
                "treated":not (r["Biosample treatments"] or e["Biosample treatment"]),
                "disease series":"/disease-series/" not in e["Related series"] and " with " not in e["Biosample summary"],
                "audit error":not r["Audit ERROR"],
                "noncompliant":not r["Audit NOT_COMPLIANT"],
                "pooled or unknown donor":donor is not None and " and " not in e["Biosample summary"]
            }
            rejection=" | ".join(reason for reason,test in checks.items() if not test)
            view=dict(tissue=tissue,term=r["Biosample term name"],file=r["File accession"],
                      experiment=r["Experiment accession"],warning=r["Audit WARNING"],
                      error=r["Audit ERROR"],excluded=rejection)
            audit.append(view)
            if not rejection:
                offers.append(dict(view,donor=donor[1],biosample=e["Biosample accession"],
                    biosample_summary=e["Biosample summary"],term_id=r["Biosample term id"],
                    assay=r["Assay"],build=r["File assembly"],stage=e["Life stage"],
                    classification=e["Biosample classification"],project=r["Project"],
                    analysis=r["File analysis title"],md5=r["md5sum"],size=r["Size"],
                    url=r["File download URL"],s3=r["s3_uri"]))
        seen=set()
        for r in sorted(offers,key=lambda o:(bool(o["warning"]),o["file"])):
            if len(seen)==2 or r["donor"] in seen:
                continue
            seen.add(r["donor"])
            sources.append(r)
        if not seen:
            failures=[r for r in audit if r["tissue"]==tissue]
            missing[tissue]=("No qualifying adult tissue file after ENCODE quality filters"
                             if failures else "No preferred adult DNase-seq tissue file for the mapped terms")
    snapshots=[dict(filename=n,url=url,sha256=sha(b)) for n,url,b in
               [("preferred.tsv",PREFERRED,tab),("experiments.tsv",REPORT,report)]]
    return sources,missing,audit,snapshots

def obtain(raw,r):
    f=r["file"]
    if not re.fullmatch(r"ENCFF[A-Z0-9]{6}",f):
        raise ValueError("Invalid accession")
    url="https://www.encodeproject.org/files/"+f+"/@@download/"+f+".bed.gz"
    if r["url"]!=url or not re.fullmatch(r"s3://encode-public/[0-9/]+[0-9a-f-]+/"+f+r"\.bed\.gz",r["s3"]):
        raise ValueError("Unexpected URL for "+f)
    s3=r["s3"].replace("s3://encode-public/","https://encode-public.s3.amazonaws.com/")
    p=raw/(f+".bed.gz")
    def verify(b):
        if len(b)!=int(r["size"]) or hashlib.md5(b).hexdigest()!=r["md5"]:
            raise ValueError("Downloaded file disagrees with ENCODE metadata: "+f)
        if "sha256" in r and sha(b)!=r["sha256"]:
            raise ValueError("Archive differs from locked source: "+f)
    if p.exists():
        b=p.read_bytes()
        verify(b)
    else:
        for i,endpoint in enumerate([s3,url,s3,url]):
            try:
                with urlopen(endpoint,timeout=65) as response:
                    b=response.read(int(r["size"])+1)
                verify(b)
                break
            except (OSError,ValueError):
                if i==3:
                    raise
                time.sleep(2+i)
        with p.open("xb") as out:
            out.write(b)
    r["sha256"]=sha(b)
    print(r["tissue"],f,len(b),flush=True)
    return p

def read_lock(path):
    def read(name):
        with path.with_name(name).open(encoding="utf8",newline="") as f:
            return list(csv.DictReader(f))
    return read("sources.csv"),{r["tissue"]:r["reason"] for r in read("manifest.csv")
            if r["status"]=="missing"},read("candidate_audit.csv"),read("searches.csv")


def verify_thresholds(raw,sources,lock):
    fields=["accession","md5sum","filter_value","filter_type","preferred_default","file_format_type"]
    url="https://www.encodeproject.org/search/?type=File&format=json&limit=all&"+urlencode(
        [("field",k) for k in fields]+[("accession",r["file"]) for r in sources])
    if lock is None:
        p=raw/"filters.json"
        if not p.is_file():
            with urlopen(url,timeout=60) as f:
                items=json.load(f)["@graph"]
            p.write_text(json.dumps(items,sort_keys=True),encoding="utf8")
        records={r["accession"]:r for r in json.loads(p.read_text(encoding="utf8"))}
        for s in sources:
            d=records[s["file"]]
            if d["md5sum"]!=s["md5"] or not d["preferred_default"] or d["file_format_type"]!="narrowPeak":
                raise ValueError("ENCODE file identity differs for "+s["file"])
            s.update(preferred_default="true",filter_type=d["filter_type"],filter_value=d["filter_value"])
    for s in sources:
        if s["preferred_default"]!="true" or s["filter_type"]!="false discovery rate percentage" or float(s["filter_value"])!=0.1:
            raise ValueError("Expected the preferred 0.1% FDR narrowPeak file for "+s["file"])
    return url

def get_all(raw,lock=None):
    sources,missing,audit,snapshots=choose(raw) if lock is None else read_lock(lock)
    if len(sources)<20 or len({r["file"] for r in sources})!=len(sources):
        raise ValueError("Incomplete or duplicate file list")
    url=verify_thresholds(raw,sources,lock)
    if lock is None:
        snapshots.append(dict(filename='filters.json',url=url,sha256=sha((raw/'filters.json').read_bytes())))
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(lambda r: obtain(raw,r),sources))
    return sources,missing,audit,snapshots

def build_one(raw,out,tissue,records):
    grouped={chrom:[] for chrom in CHROM}
    for r in records:
        n=used=0
        with gzip.open(raw/(r["file"]+".bed.gz"),"rt",encoding="ascii") as bed:
            for line in bed:
                fields=line.rstrip("\r\n").split("\t")
                if len(fields)!=10:
                    raise ValueError("Expected narrowPeak format: "+r["file"])
                n+=1
                chrom=fields[0]
                if chrom not in grouped:
                    continue
                st,en=int(fields[1]),int(fields[2])
                if not (0<=st<en<=LENGTHS[chrom]):
                    raise ValueError("Out of bounds in "+r["file"])
                used+=1
                grouped[chrom].append((st,en))
        if used<1000:
            raise ValueError("Too few autosomal/X peaks in "+r["file"])
        r.update(raw_intervals=n,retained_intervals=used)
    text=io.BytesIO()
    total=bp=0
    for chrom in CHROM:
        if not grouped[chrom]:
            raise ValueError("No peaks on "+chrom+" in "+tissue)
        merged=[]
        for st,en in sorted(grouped[chrom]):
            if merged and st<=merged[-1][1]:
                merged[-1][1]=max(merged[-1][1],en)
            else:
                merged.append([st,en])
        total+=len(merged)
        for st,en in merged:
            text.write(f"{chrom}\t{st}\t{en}\n".encode("ascii"))
            bp+=en-st
    name=tissue.lower().replace(" ","_")+".bed.gz"
    with (out/name).open("xb") as f:
        with gzip.GzipFile(filename="",mode="wb",fileobj=f,mtime=0,compresslevel=6) as z:
            z.write(text.getvalue())
    return dict(tissue=tissue,status="ok",path=name,sources=len(records),
                donors=len({r["donor"] for r in records}),intervals=total,
                sha256=sha((out/name).read_bytes()),reason="",covered_bp=bp,
                bed3_sha256=sha(text.getvalue()),
                files="|".join(r["file"] for r in records),
                terms="|".join(sorted({r["term"] for r in records})),
                files_with_warning=sum(bool(r["warning"]) for r in records))

def build(dest,lock=None):
    raw=dest/"raw"
    out=dest/"tracks"
    if out.exists():
        raise FileExistsError("Choose a fresh release folder")
    raw.mkdir(exist_ok=True,parents=True)
    sources,missing,audit,snapshots=get_all(raw,lock)
    if {r["tissue"] for r in sources}|set(missing)!=set(TERMS):
        raise ValueError("Tissue mismatch")
    out.mkdir()
    manifest=[]
    for tissue,terms in TERMS.items():
        records=[r for r in sources if r["tissue"]==tissue]
        if not records:
            item=dict(tissue=tissue,status="missing",path="",sources=0,donors=0,
                      intervals="",sha256="",reason=missing[tissue],covered_bp="",
                      bed3_sha256="",files="",terms="|".join(terms),files_with_warning="")
        else:
            if (len(records)>2 or len({r["donor"] for r in records})!=len(records)
                or any(r["term"] not in terms for r in records)):
                raise ValueError("Bad sample map for "+tissue)
            item=build_one(raw,out,tissue,records)
        manifest.append(item)
    csv_out(out/"sources.csv",sources)
    csv_out(out/"candidate_audit.csv",audit)
    csv_out(out/"searches.csv",snapshots)
    csv_out(out/"manifest.csv",manifest)
    print(f"{len(sources)} files across {len(TERMS)-len(missing)} adult tissue groups")
    print("No eligible files:",", ".join(sorted(missing)))

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("destination",type=Path)
    cli.add_argument("--lock",type=Path,help="sources.csv from a previous tracks folder")
    args=cli.parse_args()
    build(args.destination,args.lock)

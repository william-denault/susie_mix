"""Export only aggregate tables. Compare all Slider rows by gene, tissue, prior and mask."""
import csv
from pathlib import Path
import sys
from zipfile import ZipFile, ZIP_DEFLATED


def pack(out):
    job=(out/"COMPLETE").read_text().strip()
    if not job.isdigit() or out.name!="cyp_stability_v2_"+job:
        raise ValueError("Incorrect job ID or incomplete output")
    if (out/"review.zip").exists():
        raise FileExistsError(out/"review.zip")
    with (out/"fits.csv").open(newline="") as f:
        rows=list(csv.DictReader(f))
    key=("gene","tissue","prior","model")
    grouped={tuple(row[x] for x in key)+(row["stage"],):row for row in rows}
    if len(rows)!=104 or len(grouped)!=104:
        raise ValueError("Expected 46 matched Slider pairs and 12 distinct standalone controls")
    pairs=[]
    for gene,tissue in [("CYP4F11","Thyroid"),("CYP4F11","Adrenal Gland"),("TSKS","Skin")]:
        for stage in ("workhorse","matched","extended","no_null_check"):
            grouped[gene,tissue,"standalone","susie_1_0",stage]
        masks="full primary_fixed primary_only all_fixed secondary_fixed secondary_only primary_ld_fixed".split()
        if tissue=="Thyroid":
            masks+=["other_fixed","other_only"]
        for method in ("npmle","unimodal"):
            for model in masks:
                k=(gene,tissue,method,model)
                a,b=(grouped[k+(s,)] for s in ("replay","extended"))
                if any(a[x]!=b[x] for x in ("n","markers","tol","primary_free","secondary_free","ld_size")):
                    raise ValueError("Different designs or constraints in "+str(k))
                if not (int(a["cap"])==100<int(b["cap"]) and float(a["max_replay_error"])<1e-6):
                    raise ValueError("Failed replay or invalid iteration limits")
                line=dict(zip(key,k))
                for field in ("converged","iterations","n_cs","p","s_tag","distinct_tags","primary_pip",
                              "secondary_pip","s_cs_size","s_cs_lead","s_cs_lbf","s_status","dosage"):
                    line[field+"_replay"]=a[field]
                    line[field+"_extended"]=b[field]
                line["secondary_pip_change"]=float(b["secondary_pip"])-float(a["secondary_pip"])
                pairs.append(line)
    with (out/"paired.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(pairs[0]))
        w.writeheader()
        w.writerows(pairs)
    names="fits.csv paired.csv components.csv tags.csv filters.csv unfiltered.csv inputs.csv provenance.txt COMPLETE".split()
    with ZipFile(out/"review.partial","x",compression=ZIP_DEFLATED) as z:
        for name in names:
            z.write(out/name,out.name+"/"+name)
    with ZipFile(out/"review.partial") as z:
        if z.testzip() is not None or len(z.namelist())!=len(names):
            raise ValueError("Invalid review archive")
    (out/"review.partial").rename(out/"review.zip")
    print("Sync",out/"review.zip")


if __name__=="__main__":
    pack(Path(sys.argv[1]))

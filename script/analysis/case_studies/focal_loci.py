"""Audit KANK3 and L1TD1 from archived GTEx summaries, without using log BFs.

From the project root, run
python -B script/analysis/case_studies/focal_loci.py focal_loci_66173564_01
Use a new label for each run. Inputs are local one-line-per-record CSV files.
"""
import csv
import hashlib
import math
import re
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

SCAN = Path("slider_fit_npmle_unimod/summaries")
SIGNALS = SCAN / "followup/both/94cfcce881b98d68571164dbf11a29c1/all_reported/signals.csv"
MEMBERS = Path("enrichment/comparison/mix18_followup/e1997c7d83caa2c6e82a0fcef191cbf6/"
               "20261225T224609_2437963/tables/cs/cs_membership.csv")
INPUTS = {Path(__file__).resolve().relative_to(Path.cwd())}
PRIORS = ("npmle", "unimodal")
SHARED = "chr1_62195833_G_A_b38_G"
CALLS = {"Adipose Tissue", "Blood Vessel", "Breast", "Skin"}
GENOTYPES = ["lead_n0", "lead_n1", "lead_n2"]
LEAD = ["lead_delta_mean", "lead_lfsr", "lead_delta_forced"]
SET = ["cs_delta_mean", "cs_lfsr", "cs_forced_mass"]


def read(path):
    path = Path(path)
    INPUTS.add(path)
    with path.open(encoding="utf-8-sig", newline="") as f:
        header = next(f)
        subset = [line for line in f if "L1TD1" in line or "KANK3" in line]
    return [r for r in csv.DictReader([header, *subset]) if r["gene"] in ("L1TD1", "KANK3")]


def keyed(rows, columns):
    d = {}
    for r in rows:
        k = tuple(r[c] for c in columns.split())
        if k in d:
            raise ValueError(f"Duplicate key {k}")
        d[k] = r
    return d


def close(a, b):
    return math.isclose(float(a), float(b), abs_tol=1e-9)


def save(path, rows):
    with path.open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def component_rows():
    """Join on named components and allele-coded SNPs, never on printed order."""
    signals = keyed(read(SIGNALS), "method gene tissue model cs")
    membership = keyed(read(MEMBERS), "method gene tissue cs")
    result = {}
    counts = []
    for method in PRIORS:
        src = SCAN / method / "vs_susie1.0"
        e = keyed(read(f"output/slider_expression/{method}/gene_tissue.csv"), "gene tissue")
        assert len(e) == 54
        pairs = keyed(read(src/"agreement_summary.csv"), "gene tissue")
        full = keyed(read(src/"agreement_cs.csv"), "gene tissue model cs")
        cases = keyed(read(src/"plot/slider_case_credible_sets.csv"), "gene tissue cs")
        leads = keyed((z for z in read(src/"plot/multi_tissue_slider/high_purity_members.csv")
                       if z["lead"] == "TRUE"), "gene tissue cs")
        for (gene, tissue, label, cs), archived in full.items():
            model = method if label == "slider" else label
            signal = signals[method, gene, tissue, label, cs]
            expr = e[gene, tissue]
            z = dict(gene=gene, tissue=tissue, model=model, cs=cs)
            for col in ["component", "n_snps", "lead_snp", "lead_pip", "purity"]:
                z[col] = archived[col]
            z["lead_tied"] = signal["lead_tied"]
            z.update(dict.fromkeys(GENOTYPES + LEAD + SET, ""))
            z.update(n=expr["n"], zero_fraction=expr["zero_fraction"],
                     n_positive=expr["n_positive"] if label == "slider" else "",
                     high_purity=str(float(z["purity"]) > .5).upper(),
                     paired=pairs[gene, tissue]["status"], n_dup="", members=archived["members"])
            assert z["lead_snp"].rsplit("_", 1)[0] == signal["lead_snp"]
            assert z["component"] == signal["component"] and close(z["purity"],signal["purity"])
            assert len(set(z["members"].split(";"))) == int(z["n_snps"])
            if label == "slider":
                mk = gene, tissue, cs
                member = membership.get((method, *mk))
                if member:
                    assert signal["lead_snp"] == member["lead_snp"]
                    for col in ["cs_delta_mean", "cs_lfsr", "n_dup"]:
                        z[col] = member[col]
                if mk in leads:
                    q = leads[mk]
                    assert q["snp"] == z["lead_snp"] and close(q["pip"], z["lead_pip"])
                    for key in GENOTYPES:
                        z[key] = q[key[5:]]
                    assert q["status"] in ("ok","forced_delta_zero")
                    forced = q["status"] == "forced_delta_zero"
                    z.update(lead_delta_forced=str(forced).upper(),
                             lead_delta_mean="0" if forced else q["delta_mean"],
                             lead_lfsr="1" if forced else q["lfsr"])
                if mk in cases:
                    q = cases[mk]
                    assert q["lead_snp"] == z["lead_snp"] and close(q["lead_pip"],z["lead_pip"])
                    for col in GENOTYPES + LEAD + SET:
                        assert not z[col] or z[col] == q[col] or close(z[col],q[col])
                        z[col] = q[col]
                if z["n_snps"]=="1" and z["lead_delta_forced"]:
                    z["cs_forced_mass"] = "1" if z["lead_delta_forced"]=="TRUE" else "0"
                if z["lead_n0"]:
                    assert sum(int(z[k]) for k in GENOTYPES)==int(z["n"])
            k = gene, tissue, model, cs
            if k in result:
                assert label == "additive" and result[k] == z
            result[k] = z

        for (g,t), x in sorted(e.items()):
            r = pairs[g,t]
            a = [z for z in result.values() if (z["gene"], z["tissue"], z["model"]) == (g,t,"additive")]
            s = [z for z in result.values() if (z["gene"], z["tissue"], z["model"]) == (g,t,method)]
            if g=="KANK3":
                assert not a and r["additive_status"]=="missing_tissue" and r["status"]=="fit_unavailable"
            else:
                assert len(a)==int(r["n_cs_additive"]) and r["status"]=="comparable"
            assert len(s)==int(r["n_cs_slider"]) and int(x["n"])==int(r["n_slider"])
            assert int(x["n_hp"])==sum(z["high_purity"]=="TRUE" for z in s)
            if all(z["cs_lfsr"] for z in s):
                assert int(x["n_positive"])==sum(float(z["cs_lfsr"])<.05 and z["high_purity"]=="TRUE" for z in s)
            else:
                assert (g,t,method)==("KANK3","Testis","unimodal") and int(x["n_positive"])==0
            counts.append(dict(gene=g,tissue=t,method=method,n=x["n"],zero_fraction=x["zero_fraction"],
                               n_tested=r["n_snps_slider"],status=r["status"],additive_status=r["additive_status"],
                               additive_hp=sum(z["high_purity"]=="TRUE" for z in a) if g!="KANK3" else "",
                               slider_hp=x["n_hp"],slider_called_05=x["n_positive"]))
    assert len(result)==106 and len(counts)==108
    # Genotypes can be shared only across matching SNPs with the same counted allele
    # in the same donor group. Never transfer an effect estimate or sign error rate.
    geno = {}
    for z in result.values():
        if z["lead_n0"]:
            k = z["gene"], z["tissue"], z["lead_snp"], z["n"]
            v = tuple(z[c] for c in GENOTYPES)
            assert geno.setdefault(k,v)==v
    for z in result.values():
        k = z["gene"], z["tissue"], z["lead_snp"], z["n"]
        if k in geno and z["model"]!="additive":
            z.update(zip(GENOTYPES,geno[k]))
    return [result[k] for k in sorted(result)], counts


def crosscheck(rows):
    """Describe the same oriented SNP in all eligible tissues for both priors."""
    profile=[z for z in rows if z["model"] in PRIORS and z["gene"]=="L1TD1"
             and z["lead_snp"]==SHARED and z["high_purity"]=="TRUE"]
    for m in PRIORS:
        leads = [z for z in profile if z["model"]==m]
        assert len(leads)==9 and all(z["n_snps"]=="1" for z in leads)
        for field in ["lead_lfsr","cs_lfsr"]:
            assert {z["tissue"] for z in leads if float(z[field])<.05}==CALLS
        assert all(float(z["lead_delta_mean"])>0 and z["n_dup"]=="0" for z in leads)
        assert min(int(z[k]) for z in leads if z["tissue"] in CALLS for k in GENOTYPES)==60
        vessel=[z for z in rows if z["gene"]=="L1TD1" and z["tissue"]=="Blood Vessel"]
        start={z["cs"]:set(z["members"].split(";")) for z in vessel if z["model"]=="additive"}
        end={z["cs"]:set(z["members"].split(";")) for z in vessel if z["model"]==m}
        assert start.keys()=={"L1","L2"} and end.keys()=={"L1","L2","L3"}
        assert all(start[k]==end[k] for k in start) and end["L3"].isdisjoint(start["L1"]|start["L2"])
    return profile


def historical(rows, counts):
    """Record the prior additive summary separately from the unavailable live baseline."""
    key = ("KANK3","Testis")
    original = keyed(read("descriptive_results/primary_analysis_set.csv"),"gene tissue")[key]
    detail = keyed(read("descriptive_results/one_cs_overlap_and_lead_detail.csv"),"gene tissue")[key]
    pair = keyed(read("plot/matched_cs_lead_distances/matched_cs_pairs.csv"),"gene tissue pair_rank")[(*key,"1")]
    assert original["ncs_susie"]==pair["n_cs"]=="1"
    assert original["additive_lead_snp_set"]==detail["additive_lead_snp"]==pair["additive_lead_snp"]
    members = set(detail["additive_cs_snps"].split(";"))
    assert len(members)==int(original["n_add_cs_snps"])==27
    for r in counts:
        if (r["gene"],r["tissue"])==key:
            assert r["n"]==original["n_ind"]=="211" and r["n_tested"]==original["n_SNP"]=="2491"
    results=[]
    for z in rows:
        if z["gene"]!="KANK3":
            continue
        assert z["paired"]=="fit_unavailable" and z["tissue"]=="Testis"
        other = next(w for w in rows if w["gene"]=="KANK3" and w["model"]!=z["model"] and w["cs"]==z["cs"])
        s=set(z["members"].split(";"))
        assert s==set(other["members"].split(";")) and z["lead_snp"]==other["lead_snp"]
        assert len(s&members)=={"L1":25,"L2":0}[z["cs"]]
        results.append(dict(gene=z["gene"],tissue=z["tissue"],model=z["model"],cs=z["cs"],
                            historical_additive_lead=pair["additive_lead_snp"],
                            historical_additive_lead_pip=pair["additive_lead_pip"],
                            historical_additive_size=len(members),slider_size=len(s),overlap=len(s&members),
                            jaccard=len(s&members)/len(s|members),slider_lead_tied=z["lead_tied"],
                            paired="FALSE",historical_additive_members=detail["additive_cs_snps"]))
    assert len(results)==4
    return results


def main(label):
    if not __debug__ or not re.fullmatch("[a-z0-9_]+",label):
        raise ValueError("Use a new lowercase run label with Python assertions enabled.")
    dest=Path("summary/analysis")/label
    if dest.exists():
        raise FileExistsError(dest)
    rows, counts = component_rows()
    profile = crosscheck(rows)
    comparison = historical(rows,counts)
    with TemporaryDirectory(dir=dest.parent) as tmp:
        stage=Path(tmp)/label
        stage.mkdir()
        save(stage/"components.csv",rows)
        save(stage/"regions.csv",counts)
        save(stage/"l1td1_shared.csv",profile)
        save(stage/"historical.csv",comparison)
        provenance=[]
        for path in sorted(INPUTS):
            with path.open("rb") as f:
                provenance.append(dict(path=path.as_posix(),sha256=hashlib.file_digest(f,"sha256").hexdigest()))
        save(stage/"inputs.csv",provenance)
        (stage/"README.txt").write_text(
            "Run with Python 3.11+ from the susie_mix root. Use a fresh label.\n"
            "Components include all reported sets. High purity means min |r| > 0.50.\n"
            "n_positive counts high-purity CS calls at CS lfsr < 0.05 per gene, tissue and Slider prior.\n"
            "Blank cells indicate unavailable or inapplicable measurements. Fixed-zero leads have delta 0 and lfsr 1 by convention.\n"
            "KANK3 unimodal has two high-purity CSs, no calls and no exact lfsrs in this export.\n"
            "KANK3 additive details are historical only. Sample and SNP counts agree, but donor and SNP identities were not verified.\n"
            "L1TD1 profile includes the nine tissues with the same singleton lead. Tissue samples may overlap.\n"
            "For figure annotation join on gene, tissue, model and cs, then verify lead_snp.\n"
            f"Python {sys.version}\n",encoding="utf8")
        stage.rename(dest)
    print(f"{len(rows)} components, {len(counts)} regions, {len(profile)} L1TD1 profile records, {len(comparison)} historical comparisons. {dest}")


if __name__=="__main__":
    main(*sys.argv[1:])

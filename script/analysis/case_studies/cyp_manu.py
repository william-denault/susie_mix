"""Audit CYP4F11 across GTEx tissue groups. Run from the project root with a new numeric suffix."""
import gzip
import io
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

import cyp4f11_concordance as prev


BASE = Path("summary/analysis")
SCAN = Path("slider_fit_npmle_unimod/summaries")
CONCORDANCE = BASE / "cyp4f11_concordance_65958480_01"
P, S, B = prev.PRIMARY, prev.LEAD, prev.PARTNER
ALT = "chr19_15935840_C_A_b38_C"
T, A, I = "Thyroid", "Adrenal Gland", "Small Intestine"
PRIORS = prev.PRIORS
MODELS = ("additive", *PRIORS, "mix")
KEY = ["tissue", "model", "cs"]
TAGS = {"primary": P, "secondary_lead": S, "partner": B, "thyroid_additive_lead": ALT}


def gene(path):
    with path.open("rb") as f:
        d = pd.read_csv(io.BytesIO(next(f) + b"".join(line for line in f if b"CYP4F11" in line)))
    return d.loc[d.gene.eq("CYP4F11")].copy()


def dnase(archive, pooled):
    rows = []

    def inspect(stream, tissue, status, warnings=None):
        bed = None
        if stream is not None:
            bed = pd.read_csv(stream, sep="\t", header=None, usecols=[0, 1, 2], names=["chr", "start", "end"])
            bed = bed.loc[bed.chr.eq("chr19")]
            assert len(bed)
        for role, tag in TAGS.items():
            pos = int(tag.split("_")[1])
            peak = None if bed is None else bed[(bed.start < pos) & (bed.end >= pos)]
            assert peak is None or len(peak) <= 1
            rows.append(dict(tissue=tissue, track_status=status, files_with_warning=warnings,
                             role=role, snp=tag, overlap=None if peak is None else bool(len(peak)),
                             bed_start=peak.start.item() if peak is not None and len(peak) else None,
                             bed_end=peak.end.item() if peak is not None and len(peak) else None))

    inspect(pooled, "Pooled", "pooled")
    with ZipFile(archive) as z:
        manifest = pd.read_csv(z.open("tissue_dnase/tracks/manifest.csv"))
        assert len(manifest) == 27 and manifest.status.eq("ok").sum() == 22
        for r in manifest.itertuples():
            if r.status != "ok":
                inspect(None, r.tissue, r.status)
                continue
            body = z.read("tissue_dnase/tracks/" + r.path)
            assert prev.hashlib.sha256(body).hexdigest() == r.sha256
            with gzip.open(io.BytesIO(body)) as f:
                inspect(f, r.tissue, r.status, r.files_with_warning)
    return pd.DataFrame(rows)


def main(run):
    if not (__debug__ and run.isdigit()):
        raise ValueError("Keep Python assertions enabled and supply a numeric suffix.")
    out = BASE / f"cyp_manu_65958480_{run}"
    if out.exists():
        raise FileExistsError(out)
    inputs = [Path(__file__).relative_to(Path.cwd()), Path(prev.__file__).relative_to(Path.cwd())]

    def use(path, subset=True):
        inputs.append(path)
        return gene(path) if subset else pd.read_csv(path)

    sets = use(prev.PREVIOUS / "sets.csv", False)
    focus = use(prev.PREVIOUS / "focus.csv", False)
    counts = use(CONCORDANCE / "tissues.csv", False).set_index("tissue")
    primary = use(CONCORDANCE / "primary.csv", False)
    expression = use(BASE / "slider_expression/npmle/gene_tissue.csv").set_index("tissue")
    assert len(counts) == 27 and np.array_equal(counts.donors, expression.loc[counts.index, "n"])
    mix = use(prev.SNP_TABLE.parent / "mix_cs.csv")
    reference = use(prev.SNP_TABLE.parent / "regions.csv").set_index("tissue")
    pip = use(prev.SNP_TABLE).set_index(["tissue", "snp"], verify_integrity=True)
    portal = use(BASE / "switch_portal_01/aggregates.csv")
    assert set(portal.variantId) == {s.rsplit("_", 1)[0] for s in (P, ALT)}
    assert np.allclose(portal.mean_het - (portal.mean_ref + portal.mean_alt) / 2, portal.midpoint_gap)
    calls = use(prev.CALLS).rename(columns={"method": "model"})
    members, posterior = [], []
    for model in PRIORS:
        folder = SCAN / model / "vs_susie1.0/plot"
        members.append(use(folder / "multi_tissue_slider/high_purity_members.csv"))
        posterior.append(use(folder / "slider_case_credible_sets.csv"))
    members = pd.concat(members).rename(columns={"method": "model"})
    posterior = pd.concat(posterior).rename(columns={"method": "model"})
    assert not members.duplicated(KEY + ["snp"]).any()
    assert not posterior.duplicated(KEY).any()
    assert np.allclose(posterior.cs_p_recessive_like + posterior.cs_p_additive + posterior.cs_p_dominant_like, 1)
    assert np.allclose(posterior.cs_lfsr, 1 - np.maximum(posterior.cs_p_recessive_like, posterior.cs_p_dominant_like))
    assert not sets.duplicated(KEY).any()
    sets["variants"] = sets.members.map(lambda s: set(s.split(";")))
    assert (sets.variants.map(len) == sets.n_snps).all()
    assert all(r.lead_snp in r.variants for r in sets.itertuples())
    assert len(sets[sets.model.eq("mix")]) == mix.retained.sum()
    assert (sets.loc[sets.model.eq("mix"), "purity"] > .5).all()
    sets = sets.merge(calls[KEY + ["cs_delta_mean", "cs_lfsr"]], how="left", validate="1:1")
    sets = sets.merge(focus[KEY + ["component_lbf", "lead_lbf"]], how="left", validate="1:1")
    sets = sets.merge(posterior[KEY + ["cs_coverage", "cs_forced_mass", "cs_p_recessive_like",
        "cs_p_additive", "cs_p_dominant_like"]], how="left", validate="1:1")
    sets = sets.merge(mix.assign(model="mix")[KEY + ["additive_share", "recessive_share", "dominant_share"]],
                      how="left", validate="1:1")
    assert sets.model.isin(PRIORS).equals(sets.cs_lfsr.notna())
    for prior in PRIORS:
        lead = primary[primary.model.eq(prior)]
        assert len(lead) == 20 and lead.primary_is_lead.all() and (lead.delta < 0).all()
        assert (lead.n0 + lead.n1 + lead.n2 == lead.donors).all()
        if prior == "npmle":
            assert (lead.beta < 0).all()

    # The member export is restricted to recurrent SNPs. Use complete CS membership
    # from agreement_cs via sets.csv, and report partial alpha coverage explicitly.
    profile, cuts, overlaps = [], [], []
    for tissue, info in counts.iterrows():
        region = sets[sets.tissue.eq(tissue)]
        ref = region[region.model.eq("additive")]
        assert len(ref) == info.additive_sets == reference.loc[tissue, "n_add_before_purity"]
        assert reference.loc[tissue, "n_ind"] == info.donors
        baseline = set().union(*ref.variants)
        for model in MODELS:
            sub = region[region.model.eq(model)]
            all_n = info[f"{model}_sets"] if model != "mix" else reference.loc[tissue, "n_mix_before_purity"]
            retained = info[f"{model}_high_purity"] if model != "mix" else reference.loc[tissue, "n_mix"]
            assert (sub.purity > .5).sum() == retained
            if model != "mix":
                assert len(sub) == all_n
            for threshold in (.45, .49, .5, .55, .6, .65, .7, .8, .85, .9):
                if model == "mix" and threshold < .5:
                    continue
                kept = sub.loc[sub.purity > threshold]
                cuts.append(dict(tissue=tissue, model=model, strict_cutoff=threshold, count=len(kept),
                                 primary_leads=int(kept.lead_snp.eq(P).sum()), secondary_leads=int(kept.lead_snp.eq(S).sum()),
                                 secondary_overlap=sum(bool(s & {S, B}) for s in kept.variants)))
            for role, tag in TAGS.items():
                hit = sub.loc[sub.variants.map(lambda v: tag in v)]
                assert len(hit) <= 1
                stat = "lead" if len(hit) and hit.lead_snp.item() == tag else "member" if len(hit) else (
                    "outside_retained" if model == "mix" and all_n != retained else "outside" if all_n else "no_set")
                row = dict(tissue=tissue, model=model, donors=info.donors, common_snps=info.common_snps,
                           zero_counts=round(expression.loc[tissue, "zero_fraction"] * info.donors),
                           all_cs=all_n, retained_cs=retained, role=role, snp=tag, status=stat)
                if len(hit):
                    h = hit.iloc[0]
                    row.update(cs=h.cs, size=h.n_snps, purity=h.purity, retained=h.purity > .5,
                               cs_delta=h.cs_delta_mean, cs_lfsr=h.cs_lfsr, lead=h.lead_snp)
                    if stat == "lead":
                        row["pip"] = h.lead_pip
                    if model in PRIORS:
                        pr = members[(members.tissue == tissue) & (members.model == model) &
                                     (members.cs == h.cs) & (members.snp == tag)]
                        if len(pr):
                            q = pr.iloc[0]
                            assert q.n0 + q.n1 + q.n2 == info.donors
                            row.update(pip=q.pip, alpha=q.alpha, n0=q.n0, n1=q.n1, n2=q.n2,
                                       delta=q.delta_mean, lfsr=q.lfsr, delta_status=q.status)
                if model in ("mix", "additive") and (tissue, tag) in pip.index:
                    snp = pip.loc[(tissue, tag)]
                    value = snp.pip if model == "mix" else snp.additive_pip
                    if "pip" in row:
                        assert np.isclose(row["pip"], value)
                    row["pip"] = value
                    if model == "mix":
                        row.update(snp_recessive_share=snp.recessive_share, snp_dominant_share=snp.dominant_share,
                                   snp_additive_share=snp.additive_share)
                profile.append(row)
            if model not in PRIORS:
                continue
            for cs in sub.itertuples():
                m = members[(members.tissue == tissue) & (members.model == model) & (members.cs == cs.cs)]
                assert set(m.snp) <= cs.variants
                values = {"secondary_pair": {S, B}, "primary": {P}, "all_additive": baseline,
                          "retained_mix": set().union(*region.loc[region.model.eq("mix"), "variants"])}
                for name, target in values.items():
                    shared = target & cs.variants
                    mass = m.loc[m.snp.isin(shared), "alpha"].sum() if shared <= set(m.snp) else None
                    overlaps.append(dict(tissue=tissue, model=model, cs=cs.cs, size=cs.n_snps, lead=cs.lead_snp,
                                         target=name, target_size=len(target), common=len(shared),
                                         common_snps=";".join(sorted(shared)), shared_alpha=mass,
                                         n_alpha_available=len(m)))
                if cs.lead_snp == S:
                    assert tissue in (T, A) and cs.variants.isdisjoint(baseline)
                    assert len(m) == cs.n_snps and np.isclose(m.alpha.sum(), cs.cs_coverage)
                    forced = m.status.eq("forced_delta_zero")
                    assert np.isclose(m.loc[forced, "alpha"].sum() / m.alpha.sum(), cs.cs_forced_mass)
                    assert {S, B} <= cs.variants
                    if tissue == A:
                        assert cs.cs_forced_mass > .98 and m.loc[m.snp.eq(S), "n2"].item() == 4
                    else:
                        assert cs.cs_p_additive < .2 and cs.cs_p_dominant_like > .79
    profile = pd.DataFrame(profile)
    assert len(profile) == 27 * len(MODELS) * len(TAGS)
    assert len(profile[(profile.snp == S) & (profile.status == "lead")]) == 4
    peaks = [Path("tissue_dnase.zip"), Path("output/slider_followup_inputs/ucsc_hg38/wgEncodeRegDnaseClustered.bed")]
    inputs.extend(peaks)
    tables = dict(tag_profile=profile, purity=pd.DataFrame(cuts), overlap=pd.DataFrame(overlaps),
                  sets=sets.drop(columns="variants"), dnase=dnase(*peaks), thyroid_portal=portal)
    out.mkdir()
    for name, table in tables.items():
        table.to_csv(out / f"{name}.csv", index=False)
    paths = inputs + sorted(out.glob("*.csv"))
    pd.DataFrame([dict(file=p.as_posix(), sha256=prev.sha(p)) for p in paths]).to_csv(out / "manifest.csv", index=False)
    print("Output:", out)
    print(tables["dnase"].query("overlap == True").groupby("role").tissue.agg(list).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])

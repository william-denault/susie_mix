"""Reconcile five candidate regions across all 27 paired GTEx tissue groups.

From the project root run python -B script/analysis/case_studies/manuscript_candidates.py 01
with a fresh numeric suffix. Requires Python 3.11+, pandas and numpy.
"""
from hashlib import file_digest, sha256
from pathlib import Path
from zipfile import ZipFile
import gzip
import io
import re
import sys

import numpy as np
import pandas as pd

BASE = Path("summary/analysis")
ARCHIVE = Path("slider_fit_npmle_unimod/summaries")
MIX = "e1997c7d83caa2c6e82a0fcef191cbf6"
COMPARISON = Path("enrichment/comparison")
METHODS = ("npmle", "unimodal")
FOCAL = {
    "MDGA1": ("Esophagus", "Blood", "Small Intestine", "Skin"),
    "RGS11": ("Blood Vessel", "Muscle", "Adipose Tissue", "Skin"),
    "TCERG1L": ("Thyroid",),
    "TPSD1": ("Small Intestine",),
    "ZNF205": ("Blood",),
}
GT = ["gene", "tissue"]
KEY = GT + ["model", "cs"]
FILES = set()


def selected(path):
    """Stream only five genes from single-line records in large local CSVs."""
    FILES.add(path)
    pattern = re.compile(b"|".join(g.encode() for g in FOCAL))
    with path.open("rb") as f:
        data = pd.read_csv(io.BytesIO(next(f) + b"".join(s for s in f if pattern.search(s))))
    return data.loc[data.gene.isin(FOCAL)].copy()


def keyed(df, keys):
    assert not df.duplicated(keys).any()
    return df.set_index(keys).to_dict("index")


def pos(snp):
    return int(snp.split("_")[1])


def annotations(snps):
    pooled = Path("output/slider_followup_inputs/ucsc_hg38/wgEncodeRegDnaseClustered.bed")
    archive = Path("tissue_dnase.zip")
    FILES.update([pooled, archive])
    result = {}

    def intersect(source, tissue, n=None):
        peaks = pd.read_csv(source, sep="\t", usecols=[0, 1, 2], header=None, names=["chrom", "lo", "hi"])
        assert n is None or n == len(peaks)
        for chrom in {v.split("_")[0] for v in snps}:
            block = peaks[peaks.chrom == chrom]
            for v in snps:
                if v.startswith(chrom + "_"):
                    result[tissue, v] = ((block.lo < pos(v)) & (pos(v) <= block.hi)).any()

    intersect(pooled, "pooled")
    with ZipFile(archive) as z:
        manifest = pd.read_csv(z.open("tissue_dnase/tracks/manifest.csv"))
        assert manifest.tissue.nunique() == 27 and sum(manifest.status == "ok") == 22
        for r in manifest.itertuples():
            if r.status == "ok":
                data = z.read("tissue_dnase/tracks/" + r.path)
                assert sha256(data).hexdigest() == r.sha256
                intersect(io.BytesIO(gzip.decompress(data)), r.tissue, r.intervals)
    return result


def evidence():
    regions = selected(BASE / "slider_expression/npmle/gene_tissue.csv")[
        GT + ["n", "zero_fraction", "mean_cpm"]].sort_values(GT)
    assert len(regions) == 135 and regions.tissue.nunique() == 27
    sets, members = [], {}
    for method in METHODS:
        root = ARCHIVE / method / "vs_susie1.0"
        audit = selected(root / "agreement_likelihood_audit.csv").sort_values(GT)
        assert (audit.purity_threshold == .5).all() and (audit.purity_rule == ">").all()
        assert (audit.n_slider == audit.n_additive).all()
        assert (audit.n_snps_slider == audit.n_common_snps).all()
        assert (audit.n_snps_additive == audit.n_common_snps).all()
        assert (audit.sample_check == "counts_match_ids_unavailable").all()
        suffix = ["n_slider", "n_common_snps", "additive_converged", "reported_n_cs_additive", "n_cs_additive"]
        cols = ["slider_converged", "reported_n_cs_slider", "n_cs_slider", "likelihood_difference"]
        part = audit[GT + suffix + cols].rename(columns=dict(zip(cols, [
            method + "_converged", "reported_n_cs_" + method, "n_cs_" + method, method + "_2dELL"])))
        regions = regions.merge(part, on=GT + (suffix if sets else []), validate="1:1")
        table = selected(root / "agreement_cs.csv")
        add = table[table.model == "additive"].reset_index(drop=True)
        if sets:
            pd.testing.assert_frame_equal(add, sets[0])
        else:
            sets.append(add)
        sets.append(table[table.model == "slider"].assign(model=method))
        repeated = selected(root / "plot/multi_tissue_slider/high_purity_members.csv")
        plotted = selected(root / "plot/slider_case_credible_sets.csv")
        for frame, prefix in ((repeated, ""), (plotted[plotted.high_purity], "lead_")):
            for r in frame.to_dict("records"):
                key = r["gene"], r["tissue"], method, r["cs"], r[prefix + "snp"]
                fields = {k: r[prefix + k] for k in ("n0", "n1", "n2", "pip", "delta_mean", "lfsr")}
                if key in members:
                    np.testing.assert_allclose(list(fields.values()), list(members[key].values()),
                                               rtol=1e-6, atol=1e-12)
                members[key] = fields
    assert len(regions) == 135 and (regions.n == regions.n_slider).all()
    table = pd.concat(sets, ignore_index=True).sort_values(KEY)
    table["hp"] = table.purity > .5
    assert not table.duplicated(KEY).any()
    for model, group in table.groupby("model"):
        for frame, kind in ((group, "reported_n_cs_"), (group[group.hp], "n_cs_")):
            check = regions.merge(frame.groupby(GT).size().rename("actual"), on=GT, how="left")
            assert (check.actual.fillna(0) == check[kind + model]).all()
    assert table.loc[table.model != "additive", "hp"].all()
    return regions.drop(columns="n_slider"), table, members


def compare(regions, table, members):
    mask = keyed(selected(COMPARISON / "mix18_segdup" / MIX / "tables/cs_mask.csv"), KEY)
    follow = selected(COMPARISON / "mix18_followup" / MIX /
                      "20261225T224609_2437963/tables/cs/cs_membership.csv")
    calls = keyed(follow.rename(columns={"method": "model"}), KEY)
    mix = keyed(selected(Path("summary/susie_mix/iteration_018_snp") / MIX / "tables/snps.csv"), GT + ["snp"])
    logs = keyed(selected(BASE / "validated_lbf_66173564_01/sets.csv"), KEY)
    screen = selected(BASE / "gtex_critical_65958480_01/audit.csv")
    tss = screen.groupby("gene").tss.first().to_dict()
    assert screen.groupby("gene").tss.nunique().eq(1).all()
    plotted = keyed(screen, GT + ["cs", "lead_snp"])
    portal = selected(BASE / "switch_portal_01/aggregates.csv")
    ids = portal.set_index("variantId").rsid.to_dict()
    focus = table[[t in FOCAL[g] for g, t in table[GT].values]]
    anchors = {g: set(group.lead_snp) for g, group in focus[focus.hp].groupby("gene")}
    anchors["TPSD1"].update(focus.query("gene == 'TPSD1' and model == 'additive'").members.item().split(";"))
    peaks = annotations(set(table.lead_snp) | set.union(*anchors.values()))
    snps, pairs, detail = [], [], []
    grouped = dict(tuple(table.groupby(GT)))
    for r in regions.itertuples():
        g, t = r.gene, r.tissue
        group = grouped.get((g, t), table.iloc[0:0])
        by_model = {m: list(group[group.model == m].itertuples()) for m in ("additive", *METHODS)}
        for v in sorted(anchors[g], key=pos):
            e = mix.get((g, t, v), {})
            a = dict(gene=g, tissue=t, snp=v, rsid=ids.get(v[:-2]), n=r.n, zero_fraction=r.zero_fraction,
                     distance_tss_bp=abs(pos(v) - tss[g]), pooled_dnase=peaks["pooled", v],
                     matched_dnase=peaks.get((t, v)), mix018_snp_pip=e.get("pip"), susie_pip=e.get("additive_pip"))
            for model, sets in by_model.items():
                hit = [s for s in sets if v in s.members.split(";")]
                hp = [s for s in hit if s.hp]
                assert len(hp) <= 1
                state = ("lead" if hp[0].lead_snp == v else "member") if hp else (
                    "low_only" if hit else "absent_from_sets" if sets else "no_set")
                a[model + "_status"] = state
                a[model + "_all_cs"] = ";".join(s.cs for s in hit)
                if not hp:
                    continue
                s = hp[0]
                key = g, t, model, s.cs
                a[model + "_hp_size"] = s.n_snps
                if model == "additive":
                    if state == "lead":
                        if a["susie_pip"] is not None:
                            assert np.isclose(s.lead_pip, a["susie_pip"])
                        a["susie_pip"] = s.lead_pip
                    continue
                d = members.get((*key, v), {})
                if d:
                    assert sum(d[k] for k in ("n0", "n1", "n2")) == r.n
                    if state == "lead":
                        assert np.isclose(s.lead_pip, d["pip"])
                if state == "lead":
                    a[model + "_pip"] = s.lead_pip
                a.update({model + "_" + k: value for k, value in d.items()})
                a[model + "_cs_lfsr"] = calls[key]["cs_lfsr"]
                a[model + "_cs_delta"] = calls[key]["cs_delta_mean"]
            snps.append(a)

        for s in group.itertuples():
            key = g, t, s.model, s.cs
            curr = set(s.members.split(";"))
            assert len(curr) == s.n_snps and s.lead_snp in curr
            k = s.lead_snp
            call, dup, lbf = calls.get(key, {}), mask.get(key, {}), logs.get(key, {})
            assert not s.hp or dup["lead"] == k
            assert not call or call["lead_snp"] == k[:-2]
            assert not lbf or (lbf["lead_snp"] == k and lbf["lbf_status"] == "ok")
            row = dict(gene=g, tissue=t, focal=t in FOCAL[g], n=r.n, zero_fraction=r.zero_fraction,
                       model=s.model, cs=s.cs, hp=s.hp, converged=s.converged,
                       lead_snp=k, rsid=ids.get(k[:-2]), n_snps=s.n_snps, purity=s.purity, lead_pip=s.lead_pip,
                       lead_tied=dup.get("lead_tied"), n_dup=dup.get("n_dup"), lead_dup=dup.get("lead_dup"),
                       distance_tss_bp=abs(pos(k) - tss[g]), pooled_dnase=peaks["pooled", k],
                       matched_dnase=peaks.get((t, k)), component_lbf=lbf.get("component_lbf"),
                       lead_lbf=lbf.get("lead_lbf"), cs_delta=call.get("cs_delta_mean"), cs_lfsr=call.get("cs_lfsr"),
                       members=s.members)
            if s.model != "additive":
                assert call
                d = members.get((*key, k), {})
                for col in ("delta_mean", "lfsr", "n0", "n1", "n2"):
                    row["lead_" + col] = d.get(col)
                a = mix.get((g, t, k), {})
                row["susie_pip_at_lead"] = a.get("additive_pip")
                row["mix018_snp_pip_at_lead"] = a.get("pip")
                if s.model == "npmle":
                    display = plotted.get((g, t, s.cs, k), {})
                    for col in ("strict", "display_mean_gap", "display_median_gap", "display_end_change",
                                "display_min_oriented_gap", "display_drop_one_agrees"):
                        row[col] = display.get(col)
                for other in by_model["additive"] + (by_model["unimodal"] if s.model == "npmle" else []):
                    old = set(other.members.split(";"))
                    if not curr & old:
                        continue
                    pairs.append(dict(gene=g, tissue=t, model=s.model, cs=s.cs, lead=k, pip=s.lead_pip,
                                      n_snps=s.n_snps, purity=s.purity, reference=other.model, ref_cs=other.cs,
                                      ref_hp=other.hp, ref_lead=other.lead_snp, ref_pip=other.lead_pip,
                                      ref_n_snps=other.n_snps, ref_purity=other.purity,
                                      ref_pip_at_lead=other.lead_pip if k == other.lead_snp
                                      else a.get("additive_pip") if other.model == "additive"
                                      else members.get((g, t, other.model, other.cs, k), {}).get("pip"),
                                      gap_bp=abs(pos(k) - pos(other.lead_snp)), same_lead=k == other.lead_snp,
                                      exact_set=curr == old, overlap=len(curr & old),
                                      jaccard=len(curr & old) / len(curr | old), lead_in_ref=k in old,
                                      ref_lead_retained=other.lead_snp in curr,
                                      added=";".join(sorted(curr - old)), removed=";".join(sorted(old - curr))))
            detail.append(row)
    return pd.DataFrame(detail), pd.DataFrame(pairs), pd.DataFrame(snps), portal


def summarize(regions, detail, pairs, snps, portal):
    """Check planned contrasts, including matches to subthreshold sets."""
    assert len(snps) == 15 * 27 and not snps.duplicated(GT + ["snp"]).any()
    assert len(detail) == 182
    assert len(detail.query("model == 'npmle'")) == 57
    assert len(detail.query("model == 'unimodal'")) == 56
    assert (snps.groupby(["gene", "snp"]).size() == 27).all()
    for model in METHODS:
        sub = pairs[(pairs.model == model) & (pairs.reference == "additive")]
        switched = sub[sub.ref_hp & ~sub.same_lead & (sub.n_snps == 1)]
        assert switched[GT].values.tolist() == [["TPSD1", "Small Intestine"]]
        assert not switched.ref_lead_retained.item() and switched.lead_in_ref.item()
        md = sub[sub.gene == "MDGA1"]
        assert len(md) == 21 and (~md.exact_set).sum() == 5 and (~md.same_lead).sum() == 3
        assert (md.same_lead | md.exact_set).all()
        assert sub[sub.gene == "RGS11"].exact_set.all()
        assert sub[sub.gene == "RGS11"].same_lead.all()
        thyroid = sub[(sub.gene == "TCERG1L") & (sub.tissue == "Thyroid")]
        split = thyroid[~thyroid.ref_hp]
        assert set(split.cs) == {"L2", "L4"} and set(split.ref_cs) == {"L2"}
        assert split.lead_in_ref.all() and split.overlap.eq(1).all()
    small = portal[portal.gene == "TPSD1"]
    for _, release in small.groupby("release"):
        a = release[release.rsid == "rs8051930"]
        assert a.trim_gap_min.item() > release[release.rsid != "rs8051930"].trim_gap_max.max()
    out = []
    for (g, v), group in snps.groupby(["gene", "snp"]):
        dual = group.npmle_status.eq("lead") & group.unimodal_status.eq("lead")
        cs = (group.npmle_cs_lfsr < .05) & (group.unimodal_cs_lfsr < .05)
        sign = (group.npmle_delta_mean * group.unimodal_delta_mean > 0)
        both = cs & sign & (group.npmle_lfsr < .05) & (group.unimodal_lfsr < .05)
        current = dict(gene=g, snp=v, rsid=group.rsid.iloc[0], paired_tissues=len(group))
        for m in ("additive", *METHODS):
            state = group[m + "_status"]
            current[m + "_hp_memberships"] = state.isin(["lead", "member"]).sum()
            current[m + "_hp_leads"] = state.eq("lead").sum()
            if m != "additive":
                current[m + "_snp_lfsr_available"] = group[m + "_lfsr"].count()
                current[m + "_snp_calls_including_nonleads"] = group[m + "_lfsr"].lt(.05).sum()
        current.update(dual_leads=dual.sum(), dual_leads_both_cs_calls=(dual & cs).sum(),
                       dual_leads_both_cs_and_snp_calls_concordant=(dual & both).sum(),
                       dual_lead_tissues=";".join(group.loc[dual, "tissue"]),
                       supporting_tissues=";".join(group.loc[dual & both, "tissue"]))
        out.append(current)
    counts = pd.DataFrame(out)
    for p, expected in [(1245817, 3), (37695848, 5), (37639029, 2), (276040, 1), (3158913, 0)]:
        assert counts.loc[counts.snp.map(pos) == p, "dual_leads_both_cs_and_snp_calls_concordant"].item() == expected
    assert regions.groupby("gene").size().eq(27).all()
    return counts


REPORT = """# Which GTEx examples change the credible set?

## Results

**TPSD1 in Small Intestine gives the clearest change in variant priority.** Of the five genes in 135 paired regions, this is the only switch from an overlapping high-purity SuSiE set to a Slider singleton with a different lead under both priors. SuSiE ranked rs4984779 first (PIP 0.297). The eventual Slider lead rs8051930 already had PIP 0.242 in that four-SNP set. The leads are 1,992 bp apart and the minimum absolute additive correlation in the set was 0.910. They therefore tag closely correlated genotypes. The change in the shortlist is real, with no evidence here for a separate locus. The new lead is farther from the TSS (10,242 vs 8,250 bp). Three of four original members overlap the segmental duplication mask. Only rs8051930 falls outside it. This limits causal interpretation even though both Slider fits retain only this SNP.

The rs8051930 PIP is 0.971 under each prior. With 36, 53 and 26 donors the lead δ is +0.547 or +0.503 and both CS lfsrs are below 0.0003. The plotted mean gap above the midpoint is 0.615 and stays above 0.58 after any single point deletion with the fit fixed. The pooled DNase track gains a peak, but the matched track has no overlap. The same SNP leads in blood and pancreas under both priors. Both regions already had this SuSiE lead, with zeros in 30.1% and 4.4% of donors respectively and two duplicated members per Slider set.

The archived public GTEx terminal ileum plots support a larger heterozygote gap at rs8051930 than at the three alternatives in both releases. Even the lower bounds after removal of excess reference marks are 0.439 and 0.465, compared with maxima of 0.365 and 0.423 among alternatives. The display exceeds the metadata by six and three marks respectively. The Portal additive P value for rs8051930 is the least significant of the four in both releases. These overlapping releases, with different sample sizes from the analysis, provide descriptive context only.

**MDGA1 offers a useful comparison across tissues.** The 21 high-purity sets in 19 groups have identical membership and leads across Slider priors. Relative to SuSiE, membership changes in five sets. Blood and Small Intestine narrow from two SNPs to rs9349050 alone. Salivary Gland and Spleen narrow by one member and Breast gains a member. Three other sets change only the lead (Skin, Lung and Muscle). No set changes both. Both esophageal sets preserve every member and lead. Their lead δ estimates have opposite signs (+0.241 and −0.253), but the plotted heterozygote means are both above the midpoint (+0.208 and +0.264) because the endpoint contrasts reverse. The rs9349050 lead recurs in 15 tissues, with concordant CS and SNP sign calls under both priors in five. Small Intestine clears the strict screen with δ +0.438. Blood shows a larger departure (+0.489), with three zero counts among 435 donors. Both fits reached their iteration caps in these two groups. These groups illustrate increased precision at the same SNP.

**TCERG1L in Thyroid illustrates why counting sets alone can mislead.** With 390 donors, SuSiE reports three sets and two pass the purity cutoff. Both Slider priors retain four. SuSiE L2 contains two SNPs just 97 bp apart (131,203,047 and 131,203,144 on chr10) with absolute additive correlation 0.281. Each becomes a lead with a different partner, in Slider L4 and L2 respectively. These disjoint pairs have purities 0.957 and 0.910. Their NPMLE component log BFs of 5.67 and 8.32 quantify conditional association. Their CS lfsrs are 0.548 and 0.588. Only six donors have two copies at the L2 lead. The primary singleton crosses the sign threshold only under NPMLE (0.0449 vs 0.0547). Report this as a split of a low-purity set. Establishing that allowing a nonadditive primary effect explains the change would require a constrained comparison.

**RGS11 is a dosage comparison at fixed membership.** The 276,040 SNP is the same singleton in Blood Vessel, Muscle and Adipose Tissue, and a nonlead in Skin. The other 23 groups have no Slider set. In Blood Vessel both priors support δ below zero (−0.588 and −0.523, with 87 two-copy donors). Muscle has similar estimates across priors (−0.253 and −0.254) but crosses the threshold under NPMLE alone (0.036 vs 0.064). Adipose Tissue and Skin lack sign calls. The data neither demonstrate a tissue interaction nor change the retained SuSiE membership.

**ZNF205 in Blood has the longer lead displacement and weaker evidence.** The 42,327 bp separation obscures a near tie under SuSiE (0.2026 vs 0.2011), in a ten-SNP set with minimum absolute correlation 0.876. The new lead moves from 4,026 to 46,353 bp from the TSS. Both Slider priors retain the previous lead and prioritize the same new lead, but retain seven versus eight SNPs. The new lead passes both SNP sign tests and the CS lfsr crosses 0.05 (0.0494 vs 0.0551). Both fits reached their iteration caps. This is a sensitive example of re-ranking within a correlated group.

## Reading the tables

- regions.csv covers every gene and tissue, including fits with zero sets. Counts and candidate lists agree within paired comparisons. Donor identities could not be checked, and donors may overlap across tissues. Native convergence flags are shown without filtering. 2dELL is the in-sample regional comparison.
- sets.csv covers all reported sets. Additive denotes SuSiE 1.0. Slider uses NPMLE or the unimodal sensitivity prior. High purity requires minimum absolute within-set predictor correlation strictly above 0.5 in the model's coding. Only additive purity is used for statements about dosage correlation. Native log BFs test association. Display diagnostics and strict status come from the earlier selected-case audit. The strict screen requires CS lfsr below 0.05, |lead δ| above 0.42, unique lead PIP at least 0.50, at least ten donors per genotype, no zero counts and no masked Slider member.
- overlaps.csv reports every nonempty intersection against all SuSiE sets, including those below threshold, and between the two Slider priors. The reference columns describe the comparator. A changed lead within a shared set is distinct from a disjoint set. Low purity of a two-member SuSiE set gives the pair's absolute correlation. For larger focal sets the minimum is a lower bound for the two leads.
- variants.csv follows 15 exact GRCh38 identifiers across 27 groups, covering all retained leads in the focal tissues and the entire four-SNP TPSD1 set. The PLINK suffix identifies the input column. Local counts refer to globally minor dosage after QC. Positive δ means the first step accounts for more than half the fitted endpoint difference. Reversing dosage reverses δ and leaves the observed midpoint gap unchanged. Matched DNase annotations are unavailable for five groups, including blood. The pooled track has broader coverage. Blank estimates and annotations are unavailable. Membership absence cannot establish a zero PIP.
- recurrence.csv separates membership, lead status and SNP calls. A supporting tissue requires a lead in both priors, both CS and both SNP lfsrs below 0.05 and concordant SNP δ signs. SNP-level results outside the archived plots and recurrent members can be missing. Both priors use the same data. SNP-first MIX 018 PIPs are separate from SuSiE PIPs and from either Slider fit.
- portal.csv reports archived GTEx Portal aggregates for selected TPSD1 and MDGA1 variants and source URLs. No individual data or new fits were produced. manifest.csv identifies local inputs and products by SHA-256.

Reproduce from the project root with a fresh numeric suffix using
    python -B script/analysis/case_studies/manuscript_candidates.py 02
"""


def main(suffix):
    if not __debug__ or not re.fullmatch("[0-9]+", suffix):
        raise ValueError("Use a fresh numeric suffix and enable assertions")
    dst = BASE / ("manuscript_candidates_65958480_" + suffix)
    if dst.exists():
        raise FileExistsError(dst)
    regions, table, members = evidence()
    detail, pairs, snps, portal = compare(regions, table, members)
    counts = summarize(regions, detail, pairs, snps, portal)
    outputs = dict(regions=regions, sets=detail, overlaps=pairs, variants=snps, recurrence=counts, portal=portal)
    dst.mkdir()
    for name, data in outputs.items():
        data.to_csv(dst / (name + ".csv"), index=False)
        print(name, len(data))
    (dst / "review.md").write_text(REPORT, encoding="utf-8")
    entries = []
    for kind, paths in (("script", [Path(__file__).relative_to(Path.cwd())]),
                        ("input", sorted(FILES)), ("output", sorted(dst.iterdir()))):
        for p in paths:
            with p.open("rb") as f:
                entries.append(dict(kind=kind, path=p.as_posix(), sha256=file_digest(f, "sha256").hexdigest()))
    pd.DataFrame(entries).to_csv(dst / "manifest.csv", index=False)


if __name__ == "__main__":
    main(*sys.argv[1:])


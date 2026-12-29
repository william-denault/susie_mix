"""Curated project layout. Pairs are (source relative to root, new navigation path).
Edit this file when a scan or method changes. No discovery by latest mtime.
"""
import csv
import os
import re
from pathlib import Path

MIX = "results_em/iteration_018"
FIX = "slider_fit_npmle_unimod"
FOLLOW = FIX + "/summaries/followup"
SMOOTH = "results_slide_prior_smooth_em_2026-11-19/iteration_001"
ONLINE = "results_slide_prior_em"
SD = "output/slider_small_delta"
AN = "script/analysis_slider_npmle_unimod"
SCAN = "script/scan_tissue_attempt"
MODELS = ("susie_1_0","susie_mix","slider_npmle","slider_unimodal",
          "slider_smooth_uniform","slider_em_last")
SIM = ("main","n250","small_delta","direction","single_snp","maf","prior_recovery",
       "initialization")
FOLDERS = ["script/draft","archive/em","archive/scripts","archive/bundles",
           "script/plot/functions","script/plot/simulation","script/enrichment",
           "script/analysis/diagnostics","script/analysis/credible_sets",
           "script/analysis/expression","script/analysis/direction_maf",
           "script/analysis/case_studies","script/analysis/colocalization",
           "script/analysis/susie_mix","script/analysis/slider",
           "job/generate_summary","job/enrichment","job/simulation","job/em",
           "job/scan/susie_1_0","job/scan/susie_mix","job/scan/slider_em",
           "job/scan/slider_npmle_unimodal","plot/analysis","plot/summary","plot/enrichment"]
for m in MODELS:
    FOLDERS.extend([x + "/" + m for x in ("results","summary","plot/summary","plot/enrichment")])
    FOLDERS.extend(["enrichment/"+m+"/"+t for t in ("functional","conservation","colocalization")])
for name in SIM:
    FOLDERS.extend([x+"/"+name for x in ("script/simulation","simulation","plot/simulation")])
for name in ("susie_1_0","susie_mix","slider_em","slider_npmle_unimodal"):
    FOLDERS.extend([x+"/"+name for x in ("script/scan","script/generate_summary")])

def group(name):
    n = name.lower()
    if "coloc" in n or "gwas" in n: return "script/analysis/colocalization"
    if n.startswith(("generate_summary", "summarize_", "gen_last_", "descriptive")):
        tag = "susie_mix" if "em" in n and "slide" not in n else (
            "slider_em" if "slide" in n else "susie_1_0")
        return "script/generate_summary/" + tag
    if "plot" in n or "figure" in n:
        return "script/plot/functions" if "utils" in n else "script/plot/analysis"
    if "expression" in n: return "script/analysis/expression"
    if re.search("maf|direction|sign_consistency",n): return "script/analysis/direction_maf"
    if re.search("elbo|stability|likelihood|distributions",n): return "script/analysis/diagnostics"
    if re.search("cs_|_cs|purity|secondary|disagreement|lead_distance",n):
        return "script/analysis/credible_sets"
    if re.search("case|interesting|brain|additiv|idea|fsusie",n): return "script/analysis/case_studies"
    return "script/analysis/slider" if "slide" in n else "script/analysis/susie_mix"

def job_group(name):
    n = name.lower()
    if "simulation" in n or "sim_worker" in n or "additive_slide_init" in n: return "simulation"
    if "enrich" in n or "gwas" in n or "followup" in n: return "enrichment"
    if "summarize" in n or n == "generate_results": return "generate_summary"
    if n in ("test","test1"): return "scan/susie_1_0"
    if "susie_mix" in n or n in ("readme_em.md","em_prior_review.md"): return "scan/susie_mix"
    if "npmle" in n or "frozen" in n: return "scan/slider_npmle_unimodal"
    return "scan/slider_em"

def last_completed(root):
    history = root / ONLINE / "iteration_summary.csv"
    if history.is_file():
        with history.open(encoding="utf-8-sig",newline="") as f:
            valid = [int(r["iteration"]) for r in csv.DictReader(f)
                     if r.get("status","").lower()=="completed" and
                     r.get("completed","").upper() in ("TRUE","1","T") and r["iteration"].isdigit()]
        if valid:
            return ONLINE + "/iteration_%03d" % max(valid)

def paths(root, moves):
    # These are views only. A missing fit is recorded as absent in the plan.
    links = {}
    def put(src,dest):
        if dest in links and links[dest]!=src: raise ValueError(dest)
        links[dest] = src
    def many(folder, sources):
        for src in sources: put(src,folder+"/"+src.split("/")[-1])
    def children(folder):
        path = root / folder
        return sorted(path.iterdir()) if path.is_dir() else []
    for src,dest in (
        (MIX,"results/susie_mix/iteration_018"),
        (SMOOTH,"results/slider_smooth_uniform/iteration_001"),
        (ONLINE+"/iteration_summary.csv","results/slider_em_last/iteration_summary.csv"),
        (ONLINE+"/prior_history_long.csv","results/slider_em_last/prior_history_long.csv"),
        ("descriptive_results","summary/susie_1_0/descriptive"),
        ("descriptive_results_weighted","summary/susie_mix/initial_weighted"),
        (MIX+"/descriptive_results","summary/susie_mix/iteration_018"),
        ("summary_slider_em/iteration_001","summary/slider_smooth_uniform/iteration_001"),
        ("summary_slider_em/iteration_025","summary/analysis/contrast_slider_em_025"),
        ("output/figure_manuscript","summary/manuscript"),
        ("output/figure_manuscript/figures","plot/manuscript"),
        ("output/figure_manuscript/small_delta","plot/simulation/small_delta/manuscript"),
        ("plot/sim_plot","plot/simulation/main/publication"),
        ("plot/manuscript_simulations","plot/simulation/main/manuscript"),
        (MIX+"/plot","plot/summary/susie_mix/iteration_018"),
        ("summary_slider_em/iteration_001/plot","plot/summary/slider_smooth_uniform/iteration_001"),
        ("simulation_results","simulation/main/n500"),
        ("simulation results/n250_r300_v1","simulation/n250/raw"),
        ("experiments/slider_prior_recovery_sim_2026-12-01","simulation/prior_recovery/experiment"),
        ("output/slider_direction_stress","simulation/direction/stress"),
        ("output/slider_maf","simulation/maf/slider"),
        ("output/squarem_minibatch","simulation/initialization/squarem"),
        ("script/sim","script/simulation/main/engine"),
        ("script/simulation_slider_small_delta","script/simulation/small_delta/engine"),
        ("script/simulatio_script_plot","script/plot/simulation/publication"),
        ("script/figure_manuscript","script/plot/manuscript"),
        ("script/scan_job","script/scan/susie_1_0/chunks"),
        ("script/informed_em","script/scan/slider_em/informed"),
        ("experiments/slider_smooth_prior_em","script/scan/slider_em/smooth"),
        ("experiments/bootstrap_slider_discrete_unimodal0","script/scan/slider_npmle_unimodal/bootstrap"),
        ("script/analysis_slider_em/frozen_cs_refit","script/scan/slider_npmle_unimodal/learn_prior"),
        (FIX+"/runtime/scan","script/scan/slider_npmle_unimodal/fit"),
        (FIX+"/runtime","script/generate_summary/slider_npmle_unimodal/runtime"),
        ("script/analysis_slider_em","script/generate_summary/slider_em/engine"),
        (AN,"script/analysis/slider/fixed_priors"),
        (AN+"/enrichment_report","script/enrichment/report"),
        (FIX+"/summaries/enrichment_report","enrichment/comparison/report"),
        (FOLLOW,"enrichment/comparison/followup"),
        ("data/slider_enrichment_coloc","enrichment/reference/annotations"),
        (FIX+"/run.sh","job/scan/slider_npmle_unimodal/run.sh"),
        ("script/sim/jobs_slide","job/simulation/n250"),
        ("script/sim/jobs","job/simulation/main"),
        ("script/simulation_slider_small_delta/paired/scheduler.R","job/simulation/paired_scheduler.R"),
        ("results_em","archive/em/mix/history"),
        (ONLINE,"archive/em/slider/online"),
        ("results_slide_prior_informed_em","archive/em/slider/informed"),
        ("results_slide_prior_smooth_em_2026-11-19","archive/em/slider/smooth"),
        ("results_slide","archive/em/slider/early"),
        ("recovery","archive/em/recovery"),
        ("job/logs","archive/em/job_logs"),
        (FIX+"/archive","archive/scans/fixed_prior"),
        ("output/slider_expression_zeros_converged","archive/analysis/old_expression_filter"),
        (SD+"/previous_pilot","archive/simulation/previous_pilot"),
    ): put(src,dest)
    last = last_completed(root)
    if last:
        tag=last.split("/")[-1]
        put(last,"results/slider_em_last/"+tag)
        put("summary_slider_em/"+tag,"summary/slider_em_last/"+tag)
    for m in ("npmle","unimodal"):
        name = "slider_"+m
        put(FIX+"/current/"+m+"/iteration_001","results/"+name+"/iteration_001")
        put(FIX+"/current/fit_audit.csv","results/"+name+"/fit_audit.csv")
        put(FIX+"/summaries/"+m,"summary/"+name+"/scan")
        put(FIX+"/summaries/"+m+"/plot","plot/summary/"+name+"/scan")
    for x in ("previous_full","uniform_full","paired_full","paired_snp_full","zero_full"):
        put(SD+"/"+x,"simulation/small_delta/"+x)
        put(SD+"/"+x+"/summary","summary/simulation/"+x)
    for x in ("single_snp_direction","single_snp_partial","single_snp_weak_optim"):
        put("output/"+x,"simulation/single_snp/"+x)
    for folder in ("direction","expression","sharing","agreement","priors","sensitivity"):
        put("output/figure_manuscript/"+folder,"plot/analysis/"+folder)
    for x in ("enrichment","both"):
        f=root/FOLLOW/x/"latest_verified.txt"
        if f.is_file():
            key=f.read_text(encoding="utf-8-sig").strip().split("/")[-1]
            if re.fullmatch("[a-fA-F0-9]{32}",key):
                put(FOLLOW+"/"+x+"/"+key,"enrichment/comparison/"+x+"_"+key[:8])
    for x in ("slider_expression","slider_expression_zeros","slider_lead_maf","slider_sign_consistency",
              "slider_purity_gain","slider_secondary_signals","slider_likelihood_extremes"):
        put("output/"+x,"summary/analysis/"+x)
    for f in children("script/sim"):
        if f.suffix.lower() not in (".r",".md",".sbatch",".py"): continue
        n=f.name.lower()
        topic=("maf" if "maf" in n else "single_snp" if re.search("single_snp|sign_recovery",n)
               else "direction" if "direction" in n else "initialization" if re.search("init|squarem",n)
               else "n250" if re.search("run_job|write_jobs|workhorse|design",n) else "main")
        target = "script/simulation/"+topic
        if "plot" in n or "fig" in n:
            target = "script/plot/functions" if "helper" in n or "utils" in n else "script/plot/simulation"
        many(target,[f.relative_to(root).as_posix()])
    for f in children("script/figure_manuscript"):
        if f.name.startswith(("09_","10_","11_","12_","13_","15_","16_","17_")) and f.suffix==".R":
            many("script/plot/simulation",[f.relative_to(root).as_posix()])
    for f in children(SCAN):
        if f.suffix not in (".R",".py") or "brouillon" in f.name: continue
        topic = "slider_em" if "slide" in f.name else "susie_mix" if "em" in f.name else "susie_1_0"
        many("script/scan/"+topic,[SCAN+"/"+f.name])
    many("script/enrichment",[AN+"/"+x for x in ("followup_enrichment.R","followup_inputs.R",
        "followup_leads.R","prepare_followup_tracks.py","FOLLOWUP_ENRICHMENT.md","mpra_leads.R")])
    many("script/plot/functions",[AN+"/"+x for x in ("plot_functions.R","agreement_plot_functions.R",
        "agreement_likelihood_plot_functions.R","agreement_tss_plot_functions.R")])
    for f in children("script/analysis"):
        src="script/analysis/"+f.name
        if f.is_file() and src not in moves and f.suffix.lower() in (".r",".py",".sh",".md",".json",".csv"):
            many(group(f.name),[src])
    for f in children("job"):
        if (not f.name.startswith(".") and f.name!="README.md" and
                (f.suffix.lower() in (".md",".sh",".sbatch",".slurm",".py",".r") or
                 f.name in ("test","test1","slide_pilot_49201297_sacct.txt") or
                 (not f.suffix and f.name.startswith(("em_","recover_","resume_","refit_","run_",
                  "slide_","slider_","summarize_","launch_","generate_")))) and f.is_file()):
            many("job/"+job_group(f.name),["job/"+f.name])
    # Full versioned launch directories retain scheduler helpers, settings and manifests.
    for folder in ("experiments","output","workflows"):
        for f in children(folder):
            name=f.name
            src=folder+"/"+name
            if not re.match(r"^(slider_(online|2tissue|prior_informed|smooth_prior_em|initialization|l1|l10|minibatch|inplace|rolling|partial|storage|subset)|slide_prior_|em_unfiltered|squarem)",name):
                continue
            if f.is_dir():
                put(src,"archive/em/attempts/"+folder+"/"+name)
                put(src,"job/em/"+folder+"/"+name)
            elif name.endswith((".zip",".sh",".txt")): many("archive/em/packages",[src])
    many("job/em",["script/informed_em","script/initialization_attempt","script/initialization_likelihoods",
                   "script/initialization_memory_fix"])
    for f in children("script"):
        if f.name.startswith("analysis_slider_npmle_unimod_"):
            many("archive/scripts",["script/"+f.name])
    return links

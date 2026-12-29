"""RCC path map, relative to the existing susie_mix root. No filesystem changes.

The map is limited to recognized names. It never descends into fit trees,
installed libraries or user-created links. Preserve each deployment as a
single directory, including hidden files, receipts and prior iterations.
The caller owns collision checks, reference handling, logging and rollback.
"""
import os
from pathlib import Path
import re
import stat


# The baseline, if relocated, requires an explicit manifest/filename check.
# Never treat other children of results/ as original gene fits.
BASELINE_DIR = "results/susie_1_0/fits"

# These directories contain live data, dependencies or launchers. The caller
# may enable their relocation separately from the simpler root file moves.
DEPLOYMENTS = {
    "results_em": "archive/em/mix/history",
    "results_slide_prior_em": "archive/em/slider/online",
    "results_slide_prior_informed_em": "archive/em/slider/informed",
    "results_slide_prior_smooth_em_2026-11-19": "archive/em/slider/smooth",
    "results_slide": "archive/em/slider/early",
    "slider_fit_npmle_unimod": "results/slider_fixed_priors",
    "summary_slider_em": "summary/slider_em",
    "output": "summary/output",
    "experiments": "archive/em/experiments",
    "initialization_attempt": "archive/em/attempts/initialization_attempt",
    "slider_inplace_runtime_2026-10-29": "archive/em/attempts/inplace_runtime",
    "temp_plink": "workflows/scratch/temp_plink",
    "slider_secondary": "script/analysis/credible_sets/secondary_deployment",
    "delta_mix_snp": "script/simulation/small_delta/paired_release",
    "enrich_mix18": "script/enrichment/mix18_release",
    "enrich_segdup": "script/enrichment/segdup_release",
    "rcc_layout": "script/maintenance/rcc_layout",
    "rcc_segdup": "script/maintenance/rcc_segdup",
}

DIRECTORIES = dict(DEPLOYMENTS)
DIRECTORIES.update({
    "descriptive_results": "summary/susie_1_0/descriptive",
    "descriptive_results_weighted": "summary/susie_mix/initial_weighted",
    "simulation results": "simulation/main/n500",
    "simulation_results": "simulation/main/n500",
})
for release in ("small_delta", "small_delta_rcc", "delta_uniform", "delta_zero", "delta_paired"):
    DIRECTORIES[release] = "archive/simulation/releases/" + release


# Follow the existing navigation link names from moves.csv and more_views.
# The two matched-distance scripts also exist under script/analysis. Preserve
# both copies in different destinations, even if they had identical hashes.
ROOT_FILES = {
    "script/draft": (
        "brouillon_check_slider_informed_results.R", "brouillon_check_slider_results.R",
        "brouillon_check_slider_results_clean.R", "check_progress_informed start.R",
        "help.R", "kernel_attempt.R", "minibatch_em progression_estiamtion_and 20percent_unif.R",
    ),
    "script/draft/rcc": ("lik_diff.R", "reproducing_break_down.R"),
    "script/plot/legacy": (
        "plot_EM.R", "plot_matched_cs_lead_distances.R", "plot_matched_cs_lead_distances_em.R",
        "plot_posterior_cdf_last_iteration.R",
    ),
    "script/plot/legacy/rcc": (
        "plot_slider.R", "save_plot_lead_beta_vs_slider.R", "slider_em result_plot.R",
        "tss_plot.R", "tts_plot_improved.R",
    ),
    "script/plot/simulation/rcc": ("generate_sim_figures.R", "generate_sim_figures_slide_prior.R"),
    "script/scan/slider_npmle_unimodal/rcc_exploratory": (
        "basci_NPMLE_assymetric_unif_mixture.R", "boostrap_NMPLE_unimod_fitting.R",
        "bootstrap_NPMLE_assymetric_unif_mixture.R", "convincing_NPMLE_unimod.R",
        "run_mixsqp_L1.R", "unimod_no_unif_mixsqp_fit_L1.R", "unimod_unifor_start_attemp.R",
    ),
    "archive/bundles": (
        "rcc_cleanup.zip", "rcc_layout.zip", "rcc_update.zip", "rcc_update_segdup.zip",
        "susie_project_rcc.zip", "slider_enrichment_report_rcc.zip", "slider_secondary.zip",
        "enrich_mix18.zip", "enrich_segdup.zip", "delta_mix_snp.zip", "delta_uniform.zip",
        "delta_paired.zip", "delta_zero.zip", "small_delta.zip", "small_delta_rcc.zip",
        "rcc_update_n250_r300_2026-10-23.zip", "recover_simulation_checkpoints_2026-10-24.zip",
    ),
    "archive/simulation/updates/2026-10-24": (
        "RCC_SIMULATION_UPDATE.md", "SIMULATION_ROLLBACK.md", "update_manifest.json",
    ),
    "summary/susie_1_0": (
        "res_cs_errors.csv", "res_errors.csv", "res_summary.csv", "res_summary.RData",
        "res_cs_summary.csv", "res_cs_summary.RData", "duplicate_symbols.txt",
    ),
    "plot/analysis/legacy": ("Rplots.pdf",),
    "archive/logs/expression": ("slider_expr_65371360.log",),
}


def _kind(path):
    """Use lstat for every component that could be a navigation link."""
    try:
        info = path.lstat()
    except FileNotFoundError:
        return 0
    if getattr(info, "st_file_attributes", 0) & 0x400:
        return 0  # includes Windows junctions
    return stat.S_IFMT(info.st_mode)


def _files(root, source, groups):
    base = root
    for part in Path(source).parts:
        base = base / part
        if _kind(base) != stat.S_IFDIR:
            return {}
    matched = {}
    for destination, names in groups.items():
        for name in names:
            if _kind(base / name) == stat.S_IFREG:
                key = (Path(source) / name).as_posix()
                if key in matched:
                    raise ValueError("Duplicate script route: " + key)
                matched[key] = destination + "/" + name
    return matched


def routes(root):
    """Return existing root files and whole trees. No individual gene files."""
    root = Path(root)
    out = _files(root, "", ROOT_FILES)
    for name, destination in DIRECTORIES.items():
        if _kind(root / name) == stat.S_IFDIR:
            out[name] = destination
    # The RCC study has a space. If both trees exist, honor the alternate
    # rcc_flat target created by the earlier navigation pass.
    if "simulation results" in out and "simulation_results" in out:
        out["simulation results"] = "simulation/main/rcc_flat"
    return dict(sorted(out.items()))


# Only previous scheduler log families, never all *.out files. Validate the
# idle state separately before applying. These regexes do not determine it.
_LOG_PATTERNS = (
    ("susie_1_0", r"chunk_[0-9]+|cor_small_susie|testmix"),
    ("susie_mix", r"em_susie_prepare_[0-9]+"),
    ("slider_em", r"(?:em_slide_prior_prepare|slide_parallel_control|"
                  r"slide_recover_control|susie_slide_launch)_[0-9]+|"
                  r"slider_(?:agreement|summary)_[0-9]+_[0-9]+"),
)


def job_log_routes(root):
    """Map recognized flat job/ output files, excluding symlinks and subtrees."""
    folder = Path(root) / "job"
    if _kind(folder) != stat.S_IFDIR:
        return {}
    out = {}
    with os.scandir(str(folder)) as entries:
        for entry in entries:
            stem, ext = os.path.splitext(entry.name)
            if ext not in (".out", ".err") or not entry.is_file(follow_symlinks=False):
                continue
            for topic, pattern in _LOG_PATTERNS:
                if re.fullmatch(pattern, stem):
                    out["job/" + entry.name] = "archive/logs/" + topic + "/" + entry.name
                    break
    return dict(sorted(out.items()))


# Optional migrations of original flat scripts and their immediate sidecars.
# Match exactly the destinations installed by the RCC navigation pass. Keep
# the deployment launchers, checksums and other live inputs under their old
# names via the caller's compatibility mechanism whenever moving this cohort.
ANALYSIS_FILES = {
    "archive/scripts/maintenance": (
        "clean_empty_em_midway3.sh",
    ),
    "plot/analysis/legacy/script": (
        "Rplots.pdf",
    ),
    "script/analysis/case_studies": (
        "asses_brain_candidate.R", "blood_vessel_Cases.R", "case_study.R",
        "case_study_multi_tissue.R", "case_study_updated.R", "check_gene_non_additive.R",
        "check_results_idea.R", "finding_interesting_dominant_1cs.R",
        "finding_interesting_recessive_1cs.R", "fsusie_gtex_all_tissues.R", "fsusie_gtex_clean.R",
        "test_gene_additivity.R",
    ),
    "script/analysis/colocalization": (
        "README_em_coloc_screen.md", "README_em_gwas_coloc.md", "coloc_biomarker_sources.json",
        "coloc_eqtl_datasets.json", "coloc_gwas_sources.json", "coloc_molecular_io.py",
        "coloc_trait_panel.csv", "download_coloc_gwas.py", "download_em_coloc_gwas.R",
        "em_coloc_screen_utils.R", "em_gwas_coloc_utils.R", "prepare_coloc_molecular.py",
        "run_em_gwas_coloc.R", "screen_em_coloc_candidates.R",
    ),
    "script/analysis/credible_sets": (
        "1_CS_disagreement.R", "README_em_cs_tentative.md", "em_cs_agreement_utils.R",
        "em_cs_comparison_tentative_utils.R", "em_one_cs_utils.R",
        "finding_interesting_dominant_1cs_em.R", "finding_interesting_dominant_1cs_slide.R",
        "finding_interesting_recessive_1cs_em.R", "finding_interesting_recessive_1cs_slide.R",
        "investigation_disagreement_1cs.R", "slide_one_cs_utils.R", "tss_disagreement_utils.R",
    ),
    "script/analysis/diagnostics": (
        "slider_elbo_all.R", "slider_stability.R", "slider_tissue_distributions.R",
    ),
    "script/analysis/direction_maf": (
        "slider_lead_direction.R", "slider_lead_direction_zeros.R", "slider_snp_maf_RCC.R",
    ),
    "script/analysis/expression": (
        "slider_expression.R", "slider_expression_interactive.R", "slider_expression_read_counts.R",
        "slider_expression_zeros.R", "slider_expression_zeros_interactive.R",
    ),
    "script/analysis/slider": (
        "README_slide_analysis.md", "slide_analysis_utils.R", "slide_descriptive_utils.R",
    ),
    "script/analysis/susie_mix": (
        "README_em_analysis.md", "em_add1_mix2_utils.R", "em_analysis_utils.R",
    ),
    "script/generate_summary/slider_em": (
        "descriptive_results_slide.R", "generate_summary_results_slide.R",
        "summarize_slide_prior_delta.R",
    ),
    "script/generate_summary/susie_1_0": (
        "descriptive results.R", "descriptive_results_weighted.R", "generate_summary_results.R",
    ),
    "script/generate_summary/susie_mix": (
        "descriptive_results_em.R", "gen_last_em_results.R", "generate_summary_results_em.R",
    ),
    "script/plot/analysis": (
        "README_figure1_em.md", "plot_additive_1cs_vs_mix_2cs.R",
        "plot_additive_1cs_vs_mix_2cs_em.R", "plot_blood_vessel_cases.R", "plot_cs_agreement_em.R",
        "plot_cs_comparison_em_tentative.R", "plot_figure1_em.R",
        "plot_matched_cs_lead_distances.R", "plot_matched_cs_lead_distances_em.R",
        "raw_data_plot.R", "raw_data_plot_2CS_signal.R",
    ),
    "script/plot/functions": (
        "add1_mix2_plot_utils.R", "figure1_em_utils.R", "fit_mix_expression_plot_utils.R",
        "one_cs_lead_distance_plot_utils.R",
    ),
}

JOB_FILES = {
    "job/enrichment": (
        "slider_enrichment_report.sh", "slider_followup.sh", "slider_gwas.sh",
        "slider_gwas_https.sh", "slider_gwas_r.sh", "slider_gwas_resume.sh",
    ),
    "job/generate_summary": (
        "generate_results", "summarize_slider_agreement_001", "summarize_slider_em_001",
    ),
    "job/scan/slider_em": (
        "README_slide_prior_em.md", "README_slide_prior_parallel.md",
        "README_slide_prior_recovery.md", "em_susie_slide_prior", "em_susie_slide_prior_array",
        "recover_slide_prior_em", "recover_slide_prior_em_array", "resume_slide_prior_em",
        "slide_pilot_49201297_sacct.txt", "slide_prior_parallel_SHA256SUMS",
        "slide_prior_parallel_worker", "slide_prior_shared_SHA256SUMS",
        "submit_slider_plot_recovery.sh", "submit_slider_selection.sh",
    ),
    "job/scan/slider_npmle_unimodal": (
        "refit_frozen_slider_001", "refit_frozen_slider_cached", "refit_frozen_slider_cs",
        "slider_npmle_unimod", "slider_npmle_unimod_reuse100_20261206",
        "submit_frozen_slider_001.sh", "submit_frozen_slider_cached.sh",
        "submit_frozen_slider_cs.sh", "submit_slider_npmle_unimod.sh",
        "submit_slider_npmle_unimod_reuse100_20261206.sh",
    ),
    "job/scan/susie_1_0": (
        "test", "test1",
    ),
    "job/scan/susie_mix": (
        "EM_PRIOR_REVIEW.md", "README_em.md", "em_susie_mix", "em_susie_mix_array",
    ),
    "job/simulation": (
        "README_simulation_checkpoint_recovery.md", "launch_simulation_slide",
        "run_additive_slide_init", "run_simulation", "run_simulation_slide",
        "run_simulation_slide_batch_1", "run_simulation_slide_batch_2",
        "run_simulation_slide_batch_3", "slide_shared_sim_worker",
    ),
}


def script_routes(root):
    """Optional flat job and analysis migrations for a compatibility-aware caller."""
    root = Path(root)
    out = _files(root, "script/analysis", ANALYSIS_FILES)
    out.update(_files(root, "job", JOB_FILES))
    return dict(sorted(out.items()))

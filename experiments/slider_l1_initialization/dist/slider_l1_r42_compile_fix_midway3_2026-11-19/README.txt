R 4.2 / C++17 compilation repair for actual SuSiE slider L=1.

The failed job stopped while compiling susieRSlidePrior, before gene fits.
Rmath.h defines beta as Rf_beta, which collides with a C++17 math-header
reference to std::beta. The compatibility header loads the R declarations
then undefines only beta before including cpp11armadillo. C++17 remains
enabled. All numerical function bodies and all R model code are unchanged.
SOURCE_PATCH.diff and PROVENANCE.json record the exact source difference.

Upload this ZIP to /home/wdenault and run on Midway3:
cd /home/wdenault &&
unzip -o slider_l1_r42_compile_fix_midway3_rcc_2026-11-19.zip &&
cd slider_l1_r42_compile_fix_midway3_2026-11-19 &&
bash start.sh && bash status.sh

One 16G/two-CPU pi-dfreedman/caslake job rebuilds ONLY susieRSlidePrior in
the native run's existing private library, reusing its ten dependencies.
The original native code, source archive, config, expression cache and QC
are untouched. This repair is refused if native fits or a full-launch
marker already exist. No jobs are cancelled, released, or requeued.

After the package build, the original environment probe must successfully
fit actual SuSiE slider L=1. Only then is the environment certified and
the native run's preparation/three-gene smoke sequence resumed. The full
cohort is never enabled by this repair. An accounting delay may require
running this bundle's resume.sh again after the compiler job finishes.

Native results stay in:
/project2/mstephens/wdenault/susie_mix/experiments/slider_l1_initialization/run_susie_2026-11-19
Compiler logs are under environment/r42_compile_fix_2026-11-19/logs there.
The earlier custom-optimizer run_2026-11-19 remains separate and untouched.

After native status shows SMOKE_PASS.json:
bash /home/wdenault/slider_l1_susie_native_midway3_2026-11-19/check_smoke.sh
Only after reviewing that smoke report, use the original native
launch_full.sh command. Native workers remain 24G, retries 48G.

No need to re-upload or reinstall the 20 MB native scan bundle.
The compilation is performed on a compute node, not the login node.
The R header remapping is described in Writing R Extensions:
https://cran.r-project.org/doc/manuals/r-devel/R-exts.html#The-R-API

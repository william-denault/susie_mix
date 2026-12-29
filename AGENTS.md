# Working in susie_mix

Read README.md and results/README.md before changing the analysis. Keep large data, private inventories and EM metadata archives local. Use the deployed script and fit locations in script/maintenance/EM_HISTORY.md for established runs. Preserve source manifests, scheduler records and required warm starts.

- Put new analysis code in the appropriate real script/analysis subfolder, reusable drawing routines in script/plot/functions, plot drivers in script/plot/<topic>, launchers in job/<topic>, and exploratory code in script/draft.
- Use simulation/<study>, summary/<model>, enrichment/<model>/<type> and plot/<topic> for new outputs. Existing engines can keep their documented paths. Give each rerun a separate, reproducible identifier.
- Check script/maintenance/layout.py before editing a generated view. Edit the physical source, keep checksum manifests consistent and test the original entry point. Avoid recursively traversing junctions, archiving links as copies or changing old results.
- Keep model labels explicit. Preserve coding-first and SNP-first MIX summaries separately. Compare power and coverage on paired simulation draws. Label real-data differences as CS counts. Coding shares and Slider lfsr have different meanings.
- Run the relevant tests, check numerical denominators, and update the README and run or figure provenance when a workflow changes.

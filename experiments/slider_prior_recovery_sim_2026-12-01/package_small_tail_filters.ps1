param([switch]$Null50)
$ErrorActionPreference = 'Stop'
$experimentRoot = $PSScriptRoot
$workspaceRoot = Split-Path (Split-Path $experimentRoot -Parent) -Parent
$resultName = if ($Null50) { 'results_small_tail_pfilters_null50' } else { 'results_small_tail_pfilters' }
$entryName = if ($Null50) { 'run_small_tail_filters_null50.R' } else { 'run_small_tail_filters.R' }
$readmeName = if ($Null50) { 'README_small_tail_null50.txt' } else { 'README_small_tail_filters.txt' }
$resultRoot = Join-Path $experimentRoot $resultName
if (!(Test-Path -LiteralPath (Join-Path $resultRoot 'validation.txt'))) { throw 'Run the completed-result audit before packaging.' }
$bundleStage = Join-Path $workspaceRoot ('tmp/small_tail_filter_bundle_' + (Get-Date -Format 'yyyyMMdd_HHmmss'))
$bundleRoot = Join-Path $bundleStage 'slider_small_tail_filters'
$referenceRoot = Join-Path $bundleRoot 'reference_results'
New-Item -ItemType Directory -Path $referenceRoot -Force | Out-Null
$sourceFiles = @('run_simulation.R','run_fast.R','run_null20.R','run_flat_middle.R',
  'run_small_tail_filters.R','small_tail_filter_functions.R','report_small_tail_filters.R',
  'common_frozen_filter_control.R','audit_small_tail_filters.R','fast_slider.cpp',
  'README_small_tail_filters.txt')
if ($Null50) { $sourceFiles += @('run_small_tail_filters_null50.R','compare_null_fractions.R','finish_small_tail_null50.R','README_small_tail_null50.txt') }
foreach ($sourceName in $sourceFiles) { Copy-Item -LiteralPath (Join-Path $experimentRoot $sourceName) -Destination $bundleRoot }
$resultFiles = Get-ChildItem -LiteralPath $resultRoot -File | Where-Object {
  $_.Extension -in @('.csv','.png','.txt') -or $_.Name -in @('result.rds','l1_likelihoods.rds','frozen_likelihoods.rds','common_frozen_filter_control.rds')
}
foreach ($resultFile in $resultFiles) { Copy-Item -LiteralPath $resultFile.FullName -Destination $referenceRoot }
$startText = @'
In RStudio, open ENTRY_NAME and Source it.
On RCC: Rscript ENTRY_NAME
Read README_NAME for methods, dependencies and configuration.

Completed results from this run are in reference_results. A new run writes to
RESULT_NAME, so it does not overwrite the reference results.
The reference RDS files include the saved L1 and frozen L4 likelihood matrices.
Worker checkpoints and compiled binaries are intentionally omitted from this
portable bundle; they remain in the original local experiment directory.

To redraw the completed figures without fitting genes:
  options(prior_recovery.filter_report=FALSE)
  source("report_small_tail_filters.R")
  psf_report("reference_results")

The full experiment contains no online/minibatch prior updates.
'@
$startText.Replace('ENTRY_NAME',$entryName).Replace('RESULT_NAME',$resultName).Replace('README_NAME',$readmeName) | Set-Content -LiteralPath (Join-Path $bundleRoot 'START_HERE.txt') -Encoding utf8
if ($Null50) { Add-Content -LiteralPath (Join-Path $bundleRoot 'START_HERE.txt') -Value "`nRead README_small_tail_null50.txt for the 50% null scenario. The comparison figures are included; rerunning compare_null_fractions.R also needs the previous 20% result directory." }
$zipName = if ($Null50) { 'output/slider_small_tails_filters_null50_2026-12-02.zip' } else { 'output/slider_small_tails_filters_2026-12-02.zip' }
$zipPath = Join-Path $workspaceRoot $zipName
if (Test-Path -LiteralPath $zipPath) { $zipPath = Join-Path $workspaceRoot ('output/slider_small_tails_filters_' + (Get-Date -Format 'yyyyMMdd_HHmmss') + '.zip') }
Add-Type -AssemblyName System.IO.Compression.FileSystem
[System.IO.Compression.ZipFile]::CreateFromDirectory($bundleStage,$zipPath,[System.IO.Compression.CompressionLevel]::Optimal,$false)
$archive = [System.IO.Compression.ZipFile]::OpenRead($zipPath)
try {
  if ($archive.Entries.Count -lt 25) { throw 'Incomplete archive.' }
  if (!($archive.Entries.FullName -contains 'slider_small_tail_filters/reference_results/frozen_likelihoods.rds')) { throw 'Missing frozen likelihoods.' }
  Write-Output ('Archive entries: ' + $archive.Entries.Count)
} finally { $archive.Dispose() }
Get-Item -LiteralPath $zipPath | Select-Object FullName,Length

# Public, aggregate GTEx Portal queries for one variant. Keep individual marks in memory only.
param([Parameter(Mandatory)][ValidatePattern('^[0-9]+$')][string]$Suffix)
$ErrorActionPreference = 'Stop'
$destination = "summary/analysis/itg_portal_$Suffix"
if (Test-Path -LiteralPath $destination) { throw "Choose a fresh suffix" }
$api = 'https://gtexportal.org/api/v2'
$variant = 'chr16_31393250_T_C_b38'
$reports = @()
$targets = @(foreach ($release in 'gtex_v8','gtex_v10','gtex_v11') {
    $source = "$api/association/singleTissueEqtl?variantId=$variant&datasetId=$release"
    $eqtl = Invoke-RestMethod $source -TimeoutSec 45 -MaximumRetryCount 2
    if ($eqtl.paging_info.numberOfPages -ne 1 -or $eqtl.data.snpId -cne 'rs8050500' -or
        $eqtl.data.variantId -cne $variant) {throw "Unexpected SNP list"}
    $reports += $eqtl.data | Select-Object datasetId,tissueSiteDetailId,gencodeId,geneSymbol,variantId,snpId,pValue,nes,@{n='source';e={$source}}
    $hits = $eqtl.data | Where-Object geneSymbol -eq ITGAD
    $gene = @($hits.gencodeId | Sort-Object -Unique)
    if ($gene.Count -ne 1 -or $gene[0] -notlike "ENSG00000156886.*") { throw "Unexpected gene" }
    $lookup = "$api/dataset/tissueSiteDetail?datasetId=$release"
    $sites = Invoke-RestMethod $lookup -TimeoutSec 45 -MaximumRetryCount 2
    if ($sites.paging_info.numberOfPages -ne 1) {throw "Incomplete tissue list"}
    foreach ($site in $sites.data | Where-Object hasEGenes) {
        $tissue = $site.tissueSiteDetailId
        $hit = $hits | Where-Object tissueSiteDetailId -eq $tissue
        [PSCustomObject]@{
            release=$release; tissue=$tissue; gene=$gene[0]; variant=$variant
            n_site=$site.eqtlSampleSummary.totalCount; significant=[bool]$hit
            nes_reported=$hit.nes; p_reported=$hit.pValue; site_list=$lookup
            source="$api/association/dyneqtl?gencodeId=$($gene[0])&variantId=$variant&datasetId=$release&tissueSiteDetailId=$tissue"
        }
    }
})
$rows = $targets | ForEach-Object -ThrottleLimit 3 -Parallel {
    $ErrorActionPreference = 'Stop'
    $z = $_
    $row = [ordered]@{}
    foreach ($key in $z.psobject.Properties.Name) { $row[$key] = $z.$key }
    $row['utc'] = [datetime]::UtcNow.ToString('s')
    for($attempt=1; $attempt -le 3; $attempt++){
        try {
            $resp = Invoke-WebRequest -Uri $z.source -TimeoutSec 45 -SkipHttpErrorCheck
            if ($resp.StatusCode -lt 429) { break }
        } catch { if ($attempt -eq 3) { throw } }
        Start-Sleep -Seconds (2*$attempt)
    }
    $row['http'] = $resp.StatusCode
    $row['sha256'] = [Convert]::ToHexString([System.Security.Cryptography.SHA256]::HashData([Text.Encoding]::UTF8.GetBytes($resp.Content))).ToLowerInvariant()
    $r = $resp.Content | ConvertFrom-Json
    $names = 'pValue','pValueThreshold','nes','error','tStatistic','maf'
    foreach ($name in $names) { $row[$name]=$null }
    foreach ($g in 'TT','TC','CC') {
        foreach ($stat in 'n','mean','median','sd') { $row[$stat+'_'+$g]=$null }
    }
    $row['note'] = $null
    if ($resp.StatusCode -eq 200 -and $r.genotypes.Count -gt 0) {
        if ($r.variantId -cne $z.variant -or $r.gencodeId -cne $z.gene -or $r.tissueSiteDetailId -cne $z.tissue -or
            $r.data.Count -ne $r.genotypes.Count -or $r.geneSymbol -cne 'ITGAD') { throw "Mismatched portal response" }
        foreach ($name in $names) { $row[$name]=$r.$name }
        $groupCounts = @($r.homoRefCount,$r.hetCount,$r.homoAltCount)
        foreach ($x in 0,1,2) {
            $g = @('TT','TC','CC')[$x]
            $v = @(for ($i=0; $i -lt $r.data.Count; $i++) {
                if ($r.genotypes[$i] -eq $x) { [double]$r.data[$i] }
            }) | Sort-Object
            $n = $v.Count
            if ($n -ne $groupCounts[$x] -or $n -lt 2) {throw "Genotype counts in $($z.tissue)"}
            $stats = $v | Measure-Object -Average -StandardDeviation
            $row['n_'+$g]=$n
            $row['mean_'+$g]=$stats.Average
            $row['median_'+$g]=($v[[math]::Floor(($n-1)/2)]+$v[[math]::Floor($n/2)])/2
            $row['sd_'+$g]=$stats.StandardDeviation
        }
    } else {
        if ($resp.StatusCode -ge 429 -or $z.significant) {throw "Portal failure $($z.source)"}
        $row['note'] = "$($r.detail) $($r.message)".Trim().Substring(0,[Math]::Min(220,"$($r.detail) $($r.message)".Trim().Length))
    }
    [pscustomobject]$row
}
if ($rows.Count -ne $targets.Count) { throw 'Incomplete run' }
New-Item -ItemType Directory -Path $destination -ErrorAction Stop | Out-Null
$rows | Sort-Object release,tissue | Export-Csv "$destination/aggregates.csv" -NoTypeInformation
$reports | Sort-Object datasetId,geneSymbol,tissueSiteDetailId | Export-Csv "$destination/significant.csv" -NoTypeInformation
$rows | Group-Object release,http,note | Select-Object Name,Count

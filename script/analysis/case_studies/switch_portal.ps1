# Public additive checks for the localization comparisons. Run with PowerShell 7 from the project root.
# Group summaries are on the portal's dyneqtl scale, with dosage counting ALT.
# Local GTEx dosages are recoded to globally minor in ia_qc, without changing PLINK column names.
# The heterozygote mean minus the homozygote midpoint is invariant to swapping the alleles.
# n and n_* are API count fields. n_display, display_n_*, means, sample SDs and the midpoint
# gap describe the displayed arrays. trim_gap_min/max bound the latter when trimming excess
# records to the API counts. No inference on donor identity is possible from these summaries.
param([Parameter(Mandatory)][ValidatePattern('^[0-9]+$')][string]$Suffix)
$ErrorActionPreference = 'Stop'
$destination = "summary/analysis/switch_portal_$Suffix"
if (Test-Path -LiteralPath $destination) { throw "Choose a fresh suffix" }
$api = 'https://gtexportal.org/api/v2'
$ileum = 'Small_Intestine_Terminal_Ileum'
$targets = @(
    @('TPSD1',$ileum,'chr16_1242940_G_A_b38','other member'),
    @('TPSD1',$ileum,'chr16_1244024_A_G_b38','other member'),
    @('TPSD1',$ileum,'chr16_1245817_T_A_b38','Slider lead'),
    @('TPSD1',$ileum,'chr16_1247809_A_G_b38','SuSiE lead'),
    @('FAM118A','Thyroid','chr22_45411657_G_C_b38','SuSiE lead'),
    @('FAM118A','Thyroid','chr22_45335169_A_G_b38','Slider lead'),
    @('MDGA1','Whole_Blood','chr6_37695848_T_C_b38','shared lead'),
    @('MDGA1','Whole_Blood','chr6_37701865_G_A_b38','other member'),
    @('MDGA1',$ileum,'chr6_37695848_T_C_b38','shared lead'),
    @('MDGA1',$ileum,'chr6_37704146_T_G_b38','other member'),
    @('MDGA1','Skin_Not_Sun_Exposed_Suprapubic','chr6_37636832_G_T_b38','SuSiE lead'),
    @('MDGA1','Skin_Not_Sun_Exposed_Suprapubic','chr6_37639029_G_A_b38','Slider lead'),
    @('MDGA1','Skin_Sun_Exposed_Lower_leg','chr6_37636832_G_T_b38','SuSiE lead'),
    @('MDGA1','Skin_Sun_Exposed_Lower_leg','chr6_37639029_G_A_b38','Slider lead'),
    @('CYP4F11','Thyroid','chr19_15935840_C_A_b38','SuSiE lead'),
    @('CYP4F11','Thyroid','chr19_15934939_G_A_b38','Slider lead'),
    @('HLA-DOB','Nerve_Tibial','chr6_32823522_C_A_b38','SuSiE lead'),
    @('HLA-DOB','Nerve_Tibial','chr6_32819056_C_G_b38','Slider lead')
)
function Get-PublicGtexResponse([string]$Url) {
    for ($attempt=1; $attempt -le 3; $attempt++) {
        try {
            $answer = Invoke-RestMethod -Uri $Url -TimeoutSec 35 -SkipHttpErrorCheck -StatusCodeVariable httpCode
            if ($httpCode -lt 429) {
                return @{http=$httpCode; result=$answer}
            }
            if ($attempt -eq 3) { throw "GTEx returned HTTP $httpCode at $Url" }
        } catch { if ($attempt -eq 3) {throw} }
        Start-Sleep -Seconds (2*$attempt)
    }
}
$rows = @(foreach ($release in 'gtex_v8','gtex_v10') {
    # Recover release-specific GENCODE versions from the significant single-tissue index.
    # Query the dynamic endpoint for each target even if it is absent from the index.
    $index = @{}
    $genes = @{}
    foreach ($target in $targets) {
        $symbol,$site,$snp,$role = $target
        if ($index.ContainsKey($snp)) {continue}
        $url = "$api/association/singleTissueEqtl?variantId=$snp&datasetId=$release"
        $reply = Get-PublicGtexResponse $url
        $list = $reply.result
        if ($reply.http -ne 200 -or $list.paging_info.numberOfPages -gt 1) {
            throw "Incomplete GTEx index at $url"
        }
        $matches = @($list.data | Where-Object { $_.geneSymbol -ceq $symbol })
        foreach ($hit in $matches) {
            if ($hit.variantId -cne $snp -or $hit.datasetId -cne $release -or
                ($genes.ContainsKey($symbol) -and $genes[$symbol].id -cne $hit.gencodeId)) {
                throw "Inconsistent identifier at $url"
            }
            $genes[$symbol]=@{id=$hit.gencodeId; url=$url}
        }
        $names = @($list.data | Where-Object { $_.variantId -ceq $snp } | Select-Object -ExpandProperty snpId -Unique)
        if ($names.Count -gt 1) {throw "Ambiguous rsID at $url"}
        $index[$snp] = @{hits=$matches; url=$url; rs=$names[0]}
    }
    foreach ($target in $targets) {
        $symbol,$site,$snp,$role = $target
        $gene = $genes[$symbol].id
        if (-not $gene) { throw "No gene identifier for $symbol $release" }
        $reported = @($index[$snp].hits | Where-Object { $_.tissueSiteDetailId -ceq $site })
        if ($reported.Count -gt 1) { throw "Duplicated tissue association" }
        $source="$api/association/dyneqtl?gencodeId=$gene&variantId=$snp&datasetId=$release&tissueSiteDetailId=$site"
        $reply=Get-PublicGtexResponse $source
        $r=$reply.result
        $row=[ordered]@{
            release=$release; gene=$symbol; gencodeId=$gene; tissue=$site; local_role=$role
            variantId=$snp; rsid=$index[$snp].rs; ref=$snp.Split('_')[2]; alt=$snp.Split('_')[3]
            n=$null; n_display=$null; nes=$null; pValue=$null; listed=$reported.Count -eq 1
            listed_nes=$reported[0].nes; listed_pValue=$reported[0].pValue
            n_ref=$null; n_het=$null; n_alt=$null
            display_n_ref=$null; display_n_het=$null; display_n_alt=$null
            mean_ref=$null; mean_het=$null; mean_alt=$null
            sd_ref=$null; sd_het=$null; sd_alt=$null
            midpoint_gap=$null; trim_gap_min=$null; trim_gap_max=$null; http=$reply.http; note=$null
            source=$source; index_source=$index[$snp].url; gene_source=$genes[$symbol].url
            utc=[datetime]::UtcNow.ToString('s')
        }
        if ($reply.http -eq 200 -and $r.genotypes.Count -gt 0) {
            if ($r.variantId -cne $snp -or $r.gencodeId -cne $gene -or $r.tissueSiteDetailId -cne $site -or
                $r.geneSymbol -cne $symbol -or $r.genotypes.Count -ne $r.data.Count) {throw "Mismatched GTEx data at $source"}
            $row.n_display=$r.genotypes.Count
            $row.nes=$r.nes
            $row.pValue=$r.pValue
            $counts=@($r.homoRefCount,$r.hetCount,$r.homoAltCount)
            $row.n=($counts | Measure-Object -Sum).Sum
            $lower=@{}
            $upper=@{}
            foreach ($x in 0,1,2) {
                $label=@('ref','het','alt')[$x]
                $values=@(for ($i=0; $i -lt $row.n_display; $i++) {
                    if ($null -eq $r.genotypes[$i] -or $null -eq $r.data[$i]) {throw "Missing genotype or expression"}
                    if ($r.genotypes[$i] -eq $x) { [double]$r.data[$i] }
                })
                $stats=$values | Measure-Object -Average -StandardDeviation
                $row['n_'+$label]=$counts[$x]
                $row['display_n_'+$label]=$values.Count
                if ($values.Count -gt 0) { $row['mean_'+$label]=$stats.Average }
                if ($values.Count -gt 1) { $row['sd_'+$label]=$stats.StandardDeviation }
                # Some portal plot vectors have more REF marks than homoRefCount.
                # Preserve both denominators and bound the gap under every possible
                # deletion to the metadata counts, without guessing missing donors.
                if ($values.Count -ne $counts[$x]) {
                    $row.note='Display and GTEx counts differ. Means and SDs use all displayed marks.'
                }
                if ($values.Count -ge $counts[$x] -and $counts[$x] -gt 0) {
                    $ordered = $values | Sort-Object
                    $lower[$label]=($ordered | Select-Object -First $counts[$x] | Measure-Object -Average).Average
                    $upper[$label]=($ordered | Select-Object -Last $counts[$x] | Measure-Object -Average).Average
                }
            }
            if ($row.display_n_ref+$row.display_n_het+$row.display_n_alt -ne $row.n_display) { throw "Incomplete sample at $source" }
            if ($counts -contains 0 -or ($row.display_n_ref,$row.display_n_het,$row.display_n_alt -contains 0)) { $row.note='Empty genotype group' }
            else { $row.midpoint_gap=$row.mean_het-($row.mean_ref+$row.mean_alt)/2 }
            if ($lower.Count -eq 3) {
                $row.trim_gap_min=$lower.het-($upper.ref+$upper.alt)/2
                $row.trim_gap_max=$upper.het-($lower.ref+$lower.alt)/2
            }
        } else {
            $row.note="No dynamic result, HTTP $($reply.http)"
        }
        [pscustomobject]$row
    }
})
if ($rows.Count -ne 36 -or ($rows | Group-Object release,tissue,gene,variantId).Count -ne 36) { throw "Incomplete check" }
New-Item -ItemType Directory -Path $destination -ErrorAction Stop | Out-Null
$rows | Export-Csv "$destination/aggregates.csv" -NoTypeInformation
Get-FileHash -Algorithm SHA256 -LiteralPath $PSCommandPath,"$destination/aggregates.csv" |
    Select-Object @{n='path';e={(Resolve-Path -Relative -LiteralPath $_.Path).Replace('\','/')}},Hash |
    Export-Csv "$destination/manifest.csv" -NoTypeInformation
$rows | Group-Object release,http,note | Select-Object Name,Count

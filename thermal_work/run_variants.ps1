# Build the variant mesh once, then run the heat-path variants one after another.
# Run from thermal_work:  powershell -ExecutionPolicy Bypass -File .\run_variants.ps1
# Each run writes <tag>.log, <tag>_zones.csv, <tag>_summary.json and <tag>.cas.h5/.dat.h5.
# "Continue", not "Stop": in PowerShell 5.1 any stderr line from python (pyfluent warnings) becomes
# an error record and "Stop" would abort the whole batch.
$ErrorActionPreference = "Continue"
$py = ".\venv_pf241\Scripts\python.exe"

if (-not (Test-Path .\variants.msh)) {
    Write-Host "building variants.msh (same 0.5 mm grid as the baseline)"
    & $py build_mesh.py 0.5 variants.msh 2>&1 | ForEach-Object { "$_" } | Out-File -Encoding utf8 build_variants.log
}

function Run-Case($tag, $extra) {
    if (Test-Path "$tag`_summary.json") { Write-Host "skip $tag (done)"; return }
    Write-Host "running $tag : $extra"
    # not $args: that is PowerShell's automatic variable
    $cmdArgs = @("run_variant.py", "variants.msh", $tag) + ($extra -split " ")
    & $py @cmdArgs 2>&1 | ForEach-Object { "$_" } | Out-File -Encoding utf8 "$tag.log"
    Get-Content "$tag.log" -Tail 3
}

# heat paths at 65 C coolant
Run-Case "v1_sides_low"       "--sides low"
Run-Case "v2_sides_all"       "--sides all"
Run-Case "v3_overhang"        "--overhang 1"
Run-Case "v4_top"             "--top 1"
Run-Case "v5_sides_overhang"  "--sides all --overhang 1"
Run-Case "v6_all"             "--sides all --overhang 1 --top 1"

# sensitivities on the full concept
Run-Case "v6_T85"             "--sides all --overhang 1 --top 1 --T 85"
Run-Case "v6_hs115"           "--sides all --overhang 1 --top 1 --hs 1.15"
Run-Case "v6_padk8"           "--sides all --overhang 1 --top 1 --padk 8 --fillk 8"
Run-Case "v6_padk1p5"         "--sides all --overhang 1 --top 1 --padk 1.5 --fillk 1.5"

Write-Host "all done. Summaries:"
Get-ChildItem *_summary.json | ForEach-Object { $j = Get-Content $_ | ConvertFrom-Json; "{0,-20} Tmax {1,7:N1}  core {2,7:N1}  copper {3,7:N1}  fr4 {4,7:N1}" -f $j.tag, $j.Tmax_C, $j.core_Tmax_C, $j.copper_Tmax_C, $j.fr4_Tmax_C }

# Stage 3 production solves (whole charger on the shared cold plate), ONE case at a time, 4 cores.
# Run in your own PowerShell window (not through Claude Code):
#     cd "C:\IMP\claude kathal\Planar_Transformer\thermal_work"
#     powershell -ExecutionPolicy Bypass -File .\run_stage3.ps1
# Each case: about 15-30 min, ~3.5 GB RAM. Close the browser/Steam first. Safe to stop (Ctrl+C) and rerun:
# a case whose <tag>_summary.json exists is skipped.
# Meshes (794k cells each) were built with:  build_charger.py 1.0 1.5 3.0 8 cpm <option> [--rev]

$ErrorActionPreference = "Continue"
Set-Location $PSScriptRoot
$py = Join-Path $PSScriptRoot "venv_pf241\Scripts\python.exe"

# tag, mesh, extra arguments
$cases = @(
    @("cpm_plain",            "cpm_plain.msh",        ""),
    @("cpm_parallel",         "cpm_parallel.msh",     ""),
    @("cpm_slug",             "cpm_slug.msh",         ""),
    @("cpm_parallel_rev",     "cpm_parallel_rev.msh", ""),
    @("cpm_parallel_T85",     "cpm_parallel.msh",     "--T 85 --mu 0.85e-3"),
    @("cpm_parallel_alk96",   "cpm_parallel.msh",     "--alk 96")
)

function Stop-Fluent {
    Get-Process fluent, cx2410, fl2410, fl_mpi2410, mpiexec, hydra_pmi_proxy -ErrorAction SilentlyContinue |
        Stop-Process -Force -ErrorAction SilentlyContinue
}

foreach ($c in $cases) {
    $tag, $mesh, $extra = $c
    if (Test-Path "$tag`_summary.json") { Write-Host "skip $tag (summary exists)"; continue }
    if (-not (Test-Path $mesh)) { Write-Host "MISSING mesh $mesh for $tag"; continue }
    $free = [math]::Round((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory / 1MB, 1)
    Write-Host ("{0}  start {1}  ({2} GB free)" -f (Get-Date -Format HH:mm), $tag, $free)
    if ($free -lt 4) { Write-Host "  WARNING: under 4 GB free; close other programs" }
    for ($try = 1; $try -le 2; $try++) {
        Stop-Fluent
        cmd /c "`"$py`" -u run_charger.py $mesh $tag $extra > $tag.log 2>&1"
        if ($LASTEXITCODE -eq 0 -and (Test-Path "$tag`_summary.json")) { break }
        if (-not (Select-String -Path "$tag.log" -Pattern "LaunchFluentError" -Quiet)) { break }
        Write-Host "  Fluent launch failed, retrying"
    }
    Stop-Fluent
    if (Test-Path "$tag`_summary.json") {
        Write-Host ("{0}  done  {1}" -f (Get-Date -Format HH:mm), $tag)
    } else {
        Write-Host ("{0}  FAILED {1}: see {1}.log" -f (Get-Date -Format HH:mm), $tag)
    }
}

$done = $cases | ForEach-Object { $_[0] } | Where-Object { Test-Path "$_`_summary.json" }
if ($done) { & $py summarize_charger.py @done | Tee-Object -FilePath stage3_table.txt }
Write-Host "Finished. Table in stage3_table.txt; tell Claude to read it."

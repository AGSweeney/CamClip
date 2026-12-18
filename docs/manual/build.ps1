# Build the CamClip Programming and Theory Manual (CC-PM-100) with Tectonic.
# Output: docs/manual/camclip-manual.pdf.
#   powershell -ExecutionPolicy Bypass -File docs/manual/build.ps1 [-Tectonic <path to tectonic.exe>]
param([string]$Tectonic = "")
$ErrorActionPreference = "Stop"
$here = $PSScriptRoot
if ($Tectonic -eq "") {
    $found = Get-Command tectonic -ErrorAction SilentlyContinue
    if ($found) { $Tectonic = $found.Source }
    else { $Tectonic = Join-Path $env:LOCALAPPDATA "tectonic\tectonic.exe" }
}
if (-not (Test-Path $Tectonic)) { throw "Tectonic not found at $Tectonic" }

Push-Location $here
try {
    & $Tectonic -X compile camclip-manual.tex --outdir $here
    $rc = $LASTEXITCODE
}
finally { Pop-Location }
if ($rc -ne 0) { throw "Tectonic failed with exit code $rc" }
Write-Host "Built $(Join-Path $here 'camclip-manual.pdf')"

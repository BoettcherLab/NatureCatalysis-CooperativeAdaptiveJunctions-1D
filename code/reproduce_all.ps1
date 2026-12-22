# Use the same interpreter and study sequence as the macOS/Linux launcher.
param([string]$OutDir = "")
$ErrorActionPreference = "Stop"
$Driver = Join-Path $PSScriptRoot "run_all.py"
if ([string]::IsNullOrWhiteSpace($OutDir)) {
    & python $Driver
} else {
    & python $Driver --outdir $OutDir
}
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

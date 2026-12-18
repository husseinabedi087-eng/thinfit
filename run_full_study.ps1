# Full study launcher (Windows PowerShell 5.1+). Resumable: just run it again after an interruption.
#
#   powershell -ExecutionPolicy Bypass -File .\run_full_study.ps1
#   powershell -ExecutionPolicy Bypass -File .\run_full_study.ps1 -Objective deviance
#
# Parameters (all optional):
#   -Objective    neyman | deviance   XRD objective for studies 1, 2, 4 (default: neyman)
#   -Seeds        number of seeds (default 30)
#   -Out          output folder for the CSVs (default results\full)
#   -Log          log file, written in addition to the screen (default results\full_study.log)
#   -BudgetScale  multiply every evaluation budget (only for quick tests; default 1)
#   -Only         comma-separated parts, e.g. "study4,study5" (default: all, in order)
#   -NoCommit     do not commit each finished part to git
param(
    [ValidateSet("neyman", "deviance")][string]$Objective = "neyman",
    [int]$Seeds = 30,
    [string]$Out = "results\full",
    [string]$Log = "results\full_study.log",
    [double]$BudgetScale = 1.0,
    [string]$Only = "",
    [switch]$NoCommit
)

$ErrorActionPreference = "Stop"
Set-Location -Path $PSScriptRoot

# If the venv was created from an Anaconda/Miniconda Python, its OpenSSL/MKL DLLs live in
# <conda base>\Library\bin: set THINFIT_DLL_DIR to that folder (not needed for python.org builds).
if ($env:THINFIT_DLL_DIR) { $env:PATH = $env:THINFIT_DLL_DIR + ";" + $env:PATH }
# one BLAS/OpenMP thread per worker process (6 workers on 6 physical cores)
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
$env:MKL_NUM_THREADS = "1"
$env:PYTHONWARNINGS = "ignore"
$env:PYTHONUNBUFFERED = "1"

$python = Join-Path $PSScriptRoot ".venv\Scripts\python.exe"
if (-not (Test-Path $python)) { throw "Python not found at $python" }

$argList = @("examples\full_study.py", "--out", $Out, "--seeds", $Seeds, "--objective", $Objective,
             "--budget-scale", $BudgetScale.ToString([Globalization.CultureInfo]::InvariantCulture),
             "--log", $Log)
if ($Only) { $argList += @("--only", $Only) }
if ($NoCommit) { $argList += "--no-commit" }

Write-Host "Running: $python $($argList -join ' ')"
Write-Host "Log: $Log   (Ctrl+C stops; run this script again to resume)"
# full_study.py writes the log itself (stdout and tracebacks), so no Tee-Object is needed
& $python @argList
$code = $LASTEXITCODE
if ($code -ne 0) { Write-Host "full_study.py exited with code $code - see $Log" -ForegroundColor Red }
exit $code

# Compare two MF executables on the same forward problem (-F), on Windows (ifx
# builds): as run_compare_gnu.sh. The runs are one after the other.
#   powershell -File run_compare_intel.ps1 <exe A> <exe B> <model.rho> <data.dat> <fwd.ctrl> <work dir> [tol]
# Peak memory is the peak working set of the process (sampled every 0.2 s).
param([string]$A, [string]$B, [string]$Rho, [string]$Dat, [string]$Ctrl, [string]$Work, [string]$Tol = "1e-6")
$ErrorActionPreference = "Stop"
# the Intel runtime (OpenMP, MKL, MPI) on the PATH, as run_adjoint_matrix.sh does
$oneapi = "C:\Program Files (x86)\Intel\oneAPI"
$env:PATH = (@("compiler\latest\bin", "mkl\latest\bin", "mpi\latest\bin", "mpi\latest\opt\mpi\libfabric\bin") |
    ForEach-Object { Join-Path $oneapi $_ }) -join ";"
$env:PATH += ";" + [Environment]::GetEnvironmentVariable("PATH")
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$sff = Join-Path $here "..\SFF"
New-Item -ItemType Directory -Force $Work | Out-Null
$Work = (Resolve-Path $Work).Path
function Invoke-Run([string]$tag, [string]$exe) {
    $d = Join-Path $Work $tag
    if (Test-Path $d) { Remove-Item -Recurse -Force $d }
    New-Item -ItemType Directory $d | Out-Null
    Copy-Item $Rho (Join-Path $d "model.rho"); Copy-Item $Dat (Join-Path $d "data.dat"); Copy-Item $Ctrl (Join-Path $d "fwd.ctrl")
    $sw = [Diagnostics.Stopwatch]::StartNew()
    $p = Start-Process -FilePath (Resolve-Path $exe).Path -ArgumentList "-F model.rho data.dat pred.dat e.esoln fwd.ctrl" `
        -WorkingDirectory $d -RedirectStandardOutput (Join-Path $d "run.log") -RedirectStandardError (Join-Path $d "err.log") `
        -NoNewWindow -PassThru
    $null = $p.Handle   # keep the handle, so that ExitCode is available
    $peak = 0
    while (-not $p.HasExited) { try { $p.Refresh(); if ($p.PeakWorkingSet64 -gt $peak) { $peak = $p.PeakWorkingSet64 } } catch {}; Start-Sleep -Milliseconds 200 }
    $p.WaitForExit(); $sw.Stop()
    if ($p.ExitCode -ne 0) { Write-Output "$tag : the run failed (exit $($p.ExitCode))"; exit 1 }
    $log = Get-Content (Join-Path $d "run.log")
    $its = 0; $log | Select-String "finished solving:" | ForEach-Object { $its += [int](($_.Line -split '\s+') | Where-Object { $_ -match '^\d+$' } | Select-Object -First 1) }
    $ndc = ($log | Select-String "finished divergence correction").Count
    "{0,-4} peak working set {1,7:N1} MB  wall {2,8:N1} s  solver iterations {3,6}  divergence corrections {4,4}" -f $tag, ($peak/1MB), $sw.Elapsed.TotalSeconds, $its, $ndc
}
"A: $A"; "B: $B"
Invoke-Run "A" $A
Invoke-Run "B" $B
$py = if ($env:PY) { $env:PY } elseif (Get-Command python -ErrorAction SilentlyContinue) { "python" } `
      else { "C:\ProgramData\anaconda3\python.exe" }
& $py (Join-Path $sff "compare_dat.py") (Join-Path $Work "B\pred.dat") (Join-Path $Work "A\pred.dat") --label-a B --label-b A --tol $Tol --ptol 1e-3
$rc = $LASTEXITCODE
& $py (Join-Path $sff "unit\esoln_blocks.py") close (Join-Path $Work "B\e.esoln") (Join-Path $Work "A\e.esoln") $Tol "E fields, B vs A"
if ($LASTEXITCODE -ne 0) { $rc = 1 }
exit $rc

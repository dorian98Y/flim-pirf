# ============================================================
#  FLIM p_IRF  solve -> apply -> plot -> verify   (Windows / PowerShell)
#  Usage:  right-click -> Run with PowerShell
#          or:  powershell -ExecutionPolicy Bypass -File .\run_all.ps1 [outdir]
# ============================================================
$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot

# ---- locate Python (py launcher first, then python) ----
$exe = $null; $pre = @()
if (Get-Command py -ErrorAction SilentlyContinue) { $exe = 'py'; $pre = @('-3') }
elseif (Get-Command python -ErrorAction SilentlyContinue) { $exe = 'python' }
else {
    Write-Host '[ERROR] Python not found. Install 3.10+ from https://www.python.org/downloads/windows/ and tick "Add python.exe to PATH".' -ForegroundColor Red
    Read-Host 'Press Enter to exit'; exit 1
}
function Invoke-Py { param([string[]]$ArgList) & $exe @pre @ArgList }

# ---- dependencies ----
Invoke-Py @('-c', 'import numpy, sdtfile, matplotlib') 2>$null
if ($LASTEXITCODE -ne 0) {
    Write-Host '[INFO] installing numpy and sdtfile ...' -ForegroundColor Yellow
    Invoke-Py @('-m', 'pip', 'install', 'numpy', 'sdtfile', 'matplotlib')
    Invoke-Py @('-c', 'import numpy, sdtfile, matplotlib')
    if ($LASTEXITCODE -ne 0) { Write-Host '[ERROR] pip install failed.' -ForegroundColor Red; Read-Host 'Enter to exit'; exit 1 }
}

$OUT = if ($args.Count -ge 1) { $args[0] } else { 'out' }
$ref = 'data\nadh_ref.sdt'
$c1 = 'data\kidney-lbtene-fiber-highphoto.sdt'
$c2 = 'data\kidney-aki-lbtene-fiber-highphoto.sdt'

Write-Host "`n== stage 1: solve p_IRF ==" -ForegroundColor Cyan
Invoke-Py @('scripts\solve_pirf.py', '--ref', $ref, '--ch', '0', '--tau', '0.434',
            '--b', 'auto', '--bins', '64', '--out', "$OUT\pirf.npz")
if ($LASTEXITCODE -ne 0) { Read-Host 'FAILED - Enter to exit'; exit 1 }

Write-Host "`n== stage 2: apply p_IRF to cubes ==" -ForegroundColor Cyan
Invoke-Py @('scripts\apply_pirf.py', '--pirf', "$OUT\pirf.npz", '--cube', $c1, '--cube', $c2,
            '--out', "$OUT\corrected", '--block', '0', '--b', 'auto',
            '--min-photons', 'auto', '--tau-mode', 'discrete')
if ($LASTEXITCODE -ne 0) { Read-Host 'FAILED - Enter to exit'; exit 1 }

Write-Host "`n== stage 3: phasor figures (raw vs p_IRF) ==" -ForegroundColor Cyan
Invoke-Py @('scripts\plot_phasor.py', '--indir', "$OUT\corrected", '--out', "$OUT\figs")
if ($LASTEXITCODE -ne 0) { Read-Host 'FAILED - Enter to exit'; exit 1 }

Write-Host "`n== verify (15 checks) ==" -ForegroundColor Cyan
Invoke-Py @('scripts\verify_pipeline.py', '--ref', $ref, '--cube', $c1, '--cube', $c2,
            '--tau', '0.434', '--b', 'auto', '--ch', '0', '--workdir', "$OUT\verify")
if ($LASTEXITCODE -ne 0) { Read-Host 'FAILED - Enter to exit'; exit 1 }

Write-Host "`nDONE. Outputs are in $OUT" -ForegroundColor Green
Read-Host 'Press Enter to exit'

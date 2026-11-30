@echo off
rem ============================================================
rem  FLIM p_IRF  solve -> apply -> plot -> verify   (Windows / cmd)
rem  Usage:  double-click, or  run_all.bat [outdir]
rem ============================================================
chcp 65001 >nul
cd /d "%~dp0"

rem ---- locate a real Python (avoid the Microsoft Store stub) ----
set "PY="
py -3 -c "import sys" >nul 2>&1
if not errorlevel 1 set "PY=py -3"
if not defined PY (
    python -c "import sys" >nul 2>&1
    if not errorlevel 1 set "PY=python"
)
if not defined PY (
    echo [ERROR] Python not found.
    echo         Install Python 3.10+ from https://www.python.org/downloads/windows/
    echo         and tick "Add python.exe to PATH" during setup.
    echo         If you already installed it, disable the Store alias:
    echo         Settings ^> Apps ^> Advanced app settings ^> App execution aliases.
    pause
    exit /b 1
)

rem ---- dependencies ----
%PY% -c "import numpy, sdtfile, matplotlib" >nul 2>&1
if errorlevel 1 (
    echo [INFO] installing numpy and sdtfile ...
    %PY% -m pip install --quiet --upgrade pip
    %PY% -m pip install numpy sdtfile matplotlib
    %PY% -c "import numpy, sdtfile, matplotlib" >nul 2>&1
    if errorlevel 1 (
        echo [ERROR] pip install failed. Try manually:  %PY% -m pip install numpy sdtfile matplotlib
        pause
        exit /b 1
    )
)

if "%~1"=="" (set "OUT=out") else (set "OUT=%~1")

echo.
echo == stage 1: solve p_IRF ==
%PY% scripts\solve_pirf.py --ref data\nadh_ref.sdt --ch 0 --tau 0.434 --b auto --bins 64 --out "%OUT%\pirf.npz"
if errorlevel 1 goto fail

echo.
echo == stage 2: apply p_IRF to cubes ==
%PY% scripts\apply_pirf.py --pirf "%OUT%\pirf.npz" --cube data\kidney-lbtene-fiber-highphoto.sdt --cube data\kidney-aki-lbtene-fiber-highphoto.sdt --out "%OUT%\corrected" --block 0 --b auto --min-photons auto --tau-mode discrete
if errorlevel 1 goto fail

echo.
echo == stage 3: phasor figures (raw vs p_IRF) ==
%PY% scripts\plot_phasor.py --indir "%OUT%\corrected" --out "%OUT%\figs"
if errorlevel 1 goto fail

echo.
echo == verify (15 checks) ==
%PY% scripts\verify_pipeline.py --ref data\nadh_ref.sdt --cube data\kidney-lbtene-fiber-highphoto.sdt --cube data\kidney-aki-lbtene-fiber-highphoto.sdt --tau 0.434 --b auto --ch 0 --workdir "%OUT%\verify"
if errorlevel 1 goto fail

echo.
echo DONE. Outputs are in "%OUT%"
pause
exit /b 0

:fail
echo.
echo [FAILED] see the message above.
pause
exit /b 1

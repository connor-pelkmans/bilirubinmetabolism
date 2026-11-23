@echo off
setlocal
REM ===========================================================================
REM  lhs.bat - runs any step of the CC3D LHS study with CompuCell3D's Python.
REM  No "python" command needed on PATH. Double-click-safe; run from anywhere.
REM
REM    lhs screen        influence screen on the single-cell SBML
REM    lhs design        build lhs_design.csv
REM    lhs dryrun        patch run 0 only, do not launch CC3D
REM    lhs one           run sample 0 in CC3D (timing + sanity check)
REM    lhs run           full sweep (resumable)
REM    lhs analyze       score results
REM    lhs <script.py> [args]   run any script directly
REM ===========================================================================

REM ---- locate CC3D's Python (first match wins) -------------------------------
set "PY="
for %%P in (
  "C:\CompuCell3D\miniforge3\envs\cc3d_env\python.exe"
  "C:\CompuCell3D\miniforge3\python.exe"
  "%USERPROFILE%\CompuCell3D\miniforge3\envs\cc3d_env\python.exe"
) do (
  if not defined PY if exist %%P set "PY=%%~P"
)
if not defined PY (
  for /d %%E in ("C:\CompuCell3D\miniforge3\envs\*") do (
    if not defined PY if exist "%%E\python.exe" set "PY=%%E\python.exe"
  )
)
if not defined PY (
  echo [lhs] Could not find CompuCell3D's python.exe.
  echo       Edit the paths near the top of lhs.bat.
  exit /b 1
)

REM ---- always run from this folder so the scripts find each other ----------
pushd "%~dp0"
echo [lhs] python: %PY%

set "STEP=%~1"
if "%STEP%"=="" goto :usage
shift

if /i "%STEP%"=="screen"  ( "%PY%" -u lhs_screen.py -n 500 & goto :done )
if /i "%STEP%"=="design"  ( "%PY%" -u lhs_cc3d_design.py & goto :done )
if /i "%STEP%"=="dryrun"  ( "%PY%" -u lhs_cc3d_run.py --dry-run & goto :done )
if /i "%STEP%"=="one"     ( "%PY%" -u lhs_cc3d_run.py --only 0 & goto :done )
if /i "%STEP%"=="run"     ( "%PY%" -u lhs_cc3d_run.py & goto :done )
if /i "%STEP%"=="analyze" ( "%PY%" -u lhs_cc3d_analyze.py & goto :done )

REM anything else: treat as a script name plus its own arguments
"%PY%" -u %STEP% %1 %2 %3 %4 %5 %6 %7 %8 %9
goto :done

:usage
echo usage: lhs screen ^| design ^| dryrun ^| one ^| run ^| analyze
echo        lhs ^<script.py^> [args]
popd
exit /b 1

:done
set "RC=%ERRORLEVEL%"
popd
exit /b %RC%

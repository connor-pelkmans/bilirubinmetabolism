@echo off
setlocal EnableExtensions EnableDelayedExpansion
title Build Bilirubin Studio
REM ===========================================================================
REM  ONE-TIME build of "Bilirubin Studio.exe". Just double-click this.
REM
REM  Nothing is installed into CompuCell3D: the build uses its own private
REM  Python environment in %LOCALAPPDATA%\BilirubinStudio (delete any time).
REM  Needs internet the first time. The .exe goes into your Simulation folder.
REM  After this, updating Studio = replacing Studio\studio.py. No rebuild.
REM ===========================================================================
set "HERE=%~dp0"
for %%I in ("%HERE%..") do set "SIM=%%~fI"
set "APPDATA_DIR=%LOCALAPPDATA%\BilirubinStudio"
set "VENV=%APPDATA_DIR%\buildenv"
set "WORK=%APPDATA_DIR%\build"
if not exist "%APPDATA_DIR%" mkdir "%APPDATA_DIR%"

echo.
echo  Building Bilirubin Studio
echo  Output : %SIM%\Bilirubin Studio.exe
echo.
set "BASE="
for %%P in (
  "C:\CompuCell3D\miniforge3\envs\cc3d_env\python.exe"
  "C:\CompuCell3D\miniforge3\python.exe"
  "%USERPROFILE%\CompuCell3D\miniforge3\envs\cc3d_env\python.exe"
  "%USERPROFILE%\CompuCell3D\miniforge3\python.exe"
) do (
  if not defined BASE if exist %%P set "BASE=%%~P"
)
if not defined BASE (
  for /f "delims=" %%P in ('where python 2^>nul') do if not defined BASE set "BASE=%%P"
)
if not defined BASE (
  echo  Could not find a Python. Edit the paths near the top of this file.
  goto :fail
)
echo  [1/4] Using Python: %BASE%
for %%I in ("%BASE%") do set "BASEDIR=%%~dpI"

if not exist "%VENV%\Scripts\python.exe" (
  echo  [2/4] Creating build environment ^(first time only^)...
  "%BASE%" -m venv "%VENV%" || goto :fail
) else (
  echo  [2/4] Build environment already exists
)
echo  [3/4] Installing PyInstaller and numpy into the build environment...
"%VENV%\Scripts\python.exe" -m pip install --disable-pip-version-check -q --upgrade pip 2>nul
"%VENV%\Scripts\python.exe" -m pip install --disable-pip-version-check -q pyinstaller numpy || goto :fail

REM CompuCell3D's Python is a conda Python: some DLLs Python itself needs
REM (libffi for ctypes) live in Library\bin, where PyInstaller does not look.
set "PATH=%BASEDIR%Library\bin;%BASEDIR%DLLs;%BASEDIR%;%PATH%"
set "EXTRA="
for %%F in ("%BASEDIR%Library\bin\ffi*.dll" "%BASEDIR%Library\bin\libffi*.dll" "%BASEDIR%DLLs\libffi*.dll") do (
  if exist "%%~F" set EXTRA=!EXTRA! --add-binary "%%~F;."
)
echo  [4/4] Building the .exe ^(1-3 minutes^)...
if defined EXTRA echo        bundling: !EXTRA!
"%VENV%\Scripts\python.exe" -m PyInstaller --noconfirm --clean --onefile --windowed ^
  --name "Bilirubin Studio" !EXTRA! --exclude-module tkinter --exclude-module matplotlib ^
  --distpath "%SIM%" --workpath "%WORK%" --specpath "%WORK%" ^
  "%HERE%studio.py" > "%APPDATA_DIR%\build_log.txt" 2>&1
if errorlevel 1 (
  echo  PyInstaller failed. Details: %APPDATA_DIR%\build_log.txt
  goto :fail
)
echo.
echo  Done:  %SIM%\Bilirubin Studio.exe
echo.
start "" explorer /select,"%SIM%\Bilirubin Studio.exe"
pause
exit /b 0

:fail
echo.
echo  Build did not finish. "Run Studio without building.bat" in this folder
echo  starts the same app right away.
echo.
pause
exit /b 1

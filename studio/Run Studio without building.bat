@echo off
REM Starts Bilirubin Studio with CompuCell3D's Python (no .exe needed).
set "PYW="
for %%P in (
  "C:\CompuCell3D\miniforge3\envs\cc3d_env\pythonw.exe"
  "C:\CompuCell3D\miniforge3\pythonw.exe"
  "%USERPROFILE%\CompuCell3D\miniforge3\envs\cc3d_env\pythonw.exe"
) do (
  if not defined PYW if exist %%P set "PYW=%%~P"
)
if not defined PYW (
  echo Could not find CompuCell3D's pythonw.exe - edit the paths in this file.
  pause
  exit /b 1
)
start "" "%PYW%" "%~dp0studio.py"

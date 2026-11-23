@echo off
REM Conjugate warm-start check: samples 22 and 38, Gilbert's, 15,000 MCS, two runs in parallel.
REM Results go to C:\CC3D_LHS_runs\_valid_gilbert_0022 and _valid_gilbert_0038.
cd /d "%~dp0"
start "Validation gilbert 22" cmd /k lhs.bat lhs_cc3d_run.py --only 22 --arms gilbert --steps 15000 --tag valid
start "Validation gilbert 38" cmd /k lhs.bat lhs_cc3d_run.py --only 38 --arms gilbert --steps 15000 --tag valid

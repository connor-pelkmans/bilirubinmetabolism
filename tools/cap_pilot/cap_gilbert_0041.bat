@echo off
cd /d "%~dp0"
set PY=C:\CompuCell3D\miniforge3\envs\cc3d_env\python.exe
if not exist E:\CC3D_cap_pilot mkdir E:\CC3D_cap_pilot
set LOG=E:\CC3D_cap_pilot\_cap_gilbert_0041.log
echo start %date% %time% > "%LOG%"
"%PY%" -u lhs_cap_pilot.py --cap off --only 41 --arms gilbert --steps 3000 --tag capoff >> "%LOG%" 2>&1
"%PY%" -u lhs_cap_pilot.py --cap on --only 41 --arms gilbert --steps 3000 --tag capon >> "%LOG%" 2>&1
echo DONE %date% %time% >> "%LOG%"

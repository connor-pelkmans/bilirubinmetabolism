@echo off
cd /d "%~dp0"
set PY=C:\CompuCell3D\miniforge3\envs\cc3d_env\python.exe
if not exist E:\CC3D_convergence mkdir E:\CC3D_convergence
set LOG=E:\CC3D_convergence\_conv_healthy_0021.log
echo start %date% %time% > "%LOG%"
"%PY%" -u lhs_convergence.py --freq 1 --only 21 --arms healthy --steps 6000 --tag conv1 >> "%LOG%" 2>&1
"%PY%" -u lhs_convergence.py --freq 2 --only 21 --arms healthy --steps 6000 --tag conv2 >> "%LOG%" 2>&1
echo DONE %date% %time% >> "%LOG%"

@echo off
cd /d "%~dp0"
start "conv healthy 10" cmd /c conv_healthy_0010.bat
start "conv healthy 40" cmd /c conv_healthy_0040.bat
start "conv gilbert 41" cmd /c conv_gilbert_0041.bat
start "conv healthy 21" cmd /c conv_healthy_0021.bat
echo Convergence study launched: 4 runs at once (1 s step, then 2 s step).
echo Logs: E:\CC3D_convergence\_conv_*.log
timeout /t 10

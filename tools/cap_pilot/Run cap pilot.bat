@echo off
cd /d "%~dp0"
start "cap healthy 21" cmd /c cap_healthy_0021.bat
start "cap healthy 10" cmd /c cap_healthy_0010.bat
start "cap gilbert 41" cmd /c cap_gilbert_0041.bat
echo Cap pilot launched: 3 streams, each runs cap OFF then cap ON (6 runs, 3000 MCS).
echo Logs: E:\CC3D_cap_pilot\_cap_*.log
echo When all three say DONE, run: python compare_cap_pilot.py
timeout /t 10

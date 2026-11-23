@echo off
title Bilirubin sweep - CPU pinning + High priority (leave this window open)
"C:\CompuCell3D\miniforge3\envs\cc3d_env\python.exe" -u "%~dp0cpu_pinner.py"
pause

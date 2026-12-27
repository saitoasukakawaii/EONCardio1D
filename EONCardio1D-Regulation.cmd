@echo off
setlocal
python -B "%~dp0scripts\regulation_panel.py" %*
if errorlevel 1 pause

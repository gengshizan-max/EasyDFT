@echo off
REM Launch EasyDFT GUI on Windows.
REM Double-click this file, or run from cmd: launch_easydft.bat

cd /d "%~dp0"

REM Check that Python is on PATH
where python >nul 2>&1
if errorlevel 1 (
    echo.
    echo ERROR: Python is not installed or not on PATH.
    echo.
    echo Install Python 3.10+ from https://python.org first, then re-run this script.
    echo.
    pause
    exit /b 1
)

REM Auto-install deps on first run (idempotent — pip is fast when nothing to do)
python -m pip install --quiet -r requirements.txt

REM Launch the GUI
echo Starting EasyDFT GUI at http://localhost:8501 ...
python -m easydft gui

pause

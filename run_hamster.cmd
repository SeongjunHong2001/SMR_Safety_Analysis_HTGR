@echo off
title HAMSTER - HTGR Analysis
chcp 65001 >nul
setlocal
rem The dedicated interactive console should not inherit Codex's no-color setting.
set "NO_COLOR="
cd /d "%~dp0"
set PYTHONIOENCODING=utf-8
if exist ".venv\Scripts\python.exe" (
    ".venv\Scripts\python.exe" -u main.py --menu
) else (
    python -u main.py --menu
)
if errorlevel 1 (
    echo.
    echo HAMSTER failed. Install dependencies: python -m pip install -r requirements.txt
    pause
)
endlocal

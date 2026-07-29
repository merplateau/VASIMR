@echo off
setlocal
set "MONITOR_PORT=%~1"
if "%MONITOR_PORT%"=="" set "MONITOR_PORT=8765"
set "MONITOR_DATA=%~2"
if "%MONITOR_DATA%"=="" set "MONITOR_DATA=D:\Data"
set "MONITOR_PY=%USERPROFILE%\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"

if not exist "%MONITOR_PY%" (
    echo ERROR: bundled Python not found:
    echo   %MONITOR_PY%
    exit /b 2
)

"%MONITOR_PY%" "%~dp0src\live_convergence_monitor.py" --host 127.0.0.1 --port %MONITOR_PORT% --data-root "%MONITOR_DATA%"
exit /b %ERRORLEVEL%

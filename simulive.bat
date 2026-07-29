@echo off
setlocal
set "SIMULIVE_PORT=%~1"
if "%SIMULIVE_PORT%"=="" set "SIMULIVE_PORT=8765"
set "SIMULIVE_DATA=%~2"
if "%SIMULIVE_DATA%"=="" set "SIMULIVE_DATA=D:\Data"
set "SIMULIVE_PY=%USERPROFILE%\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"

if not exist "%SIMULIVE_PY%" (
    echo ERROR: bundled Python not found:
    echo   %SIMULIVE_PY%
    exit /b 2
)

"%SIMULIVE_PY%" "%~dp0src\simulive.py" --host 127.0.0.1 --port %SIMULIVE_PORT% --data-root "%SIMULIVE_DATA%"
exit /b %ERRORLEVEL%

@echo off
setlocal

if "%~1"=="" (
    echo Usage: plot_particles.bat CASE_OR_PATH [plot options]
    echo Example: plot_particles.bat 6.0.16@3 --snapshot latest
    exit /b 2
)

set "CASE_ARG=%~1"
if exist "%CASE_ARG%\1parameter.dat" (
    set "CASE_PATH=%CASE_ARG%"
) else (
    set "CASE_PATH=D:\Data\%CASE_ARG%"
)

set "PYTHON_EXE="
python -c "import sys" >nul 2>nul
if not errorlevel 1 set "PYTHON_EXE=python"
if not defined PYTHON_EXE if exist "%USERPROFILE%\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe" (
    set "PYTHON_EXE=%USERPROFILE%\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe"
)
if not defined PYTHON_EXE (
    echo ERROR: Python 3 was not found.
    exit /b 2
)

"%PYTHON_EXE%" "%~dp0src\plot_particle_distribution.py" "%CASE_PATH%" %2 %3 %4 %5 %6 %7 %8 %9
exit /b %errorlevel%

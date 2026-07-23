@echo off
setlocal

call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat"
if errorlevel 1 (
    echo Failed to load Intel oneAPI environment.
    exit /b 1
)

call "%~dp0run.bat" %*
exit /b %ERRORLEVEL%

@echo off
setlocal EnableExtensions EnableDelayedExpansion

set "ROOT=%~dp0"
rem Device Guard on this workstation blocks newly linked executables in tmp,
rem while the versioned solver build directory is explicitly executable.
set "TEST_EXE=%ROOT%bin\zeta_runtime_test.exe"

call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat"
if errorlevel 1 (
    echo ERROR: failed to load the Intel oneAPI environment.
    exit /b 2
)

pushd "%ROOT%src" >nul
ifx /nologo /traceback /Od /check:all fun_zeta.f90 check_zeta_runtime.f90 /object:..\tmp\ -o "!TEST_EXE!"
set "BUILD_RC=%ERRORLEVEL%"
popd >nul
if not "%BUILD_RC%"=="0" exit /b %BUILD_RC%

"%TEST_EXE%"
set "TEST_RC=%ERRORLEVEL%"

del /q "%ROOT%bin\zeta_runtime_test.exe" >nul 2>&1
del /q "%ROOT%bin\zeta_runtime_test.pdb" >nul 2>&1
del /q "%ROOT%tmp\fun_zeta.obj" >nul 2>&1
del /q "%ROOT%tmp\check_zeta_runtime.obj" >nul 2>&1

exit /b %TEST_RC%

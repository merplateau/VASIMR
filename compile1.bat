@echo off
setlocal EnableExtensions EnableDelayedExpansion

set "ROOT=%~dp0"
set "V="
set "DEBUG=0"

rem A versioned executable is a release artifact.  It may only be produced
rem from a clean worktree at the matching annotated Git tag.
:parse
if "%~1"=="" goto after_parse
if /i "%~1"=="-d" (
    set "DEBUG=1"
    shift
    goto parse
)
if /i "%~1"=="--debug" (
    set "DEBUG=1"
    shift
    goto parse
)
if defined V (
    echo ERROR: supply exactly one version, for example: compile1.bat 6.0.1
    exit /b 2
)
set "V=%~1"
shift
goto parse

:after_parse
if not defined V (
    echo Usage: compile1.bat [-d] X.Y.Z
    exit /b 2
)

set "HYPIC_REQUESTED_VERSION=%V%"
powershell -NoProfile -Command "if ($env:HYPIC_REQUESTED_VERSION -match '^\d+\.\d+\.\d+$') { exit 0 } else { exit 1 }" >nul 2>&1
if errorlevel 1 (
    echo ERROR: version must have the numeric X.Y.Z form; got "%V%".
    exit /b 2
)

pushd "%ROOT%" >nul
git rev-parse --is-inside-work-tree >nul 2>&1
if errorlevel 1 (
    echo ERROR: %ROOT% is not a Git worktree.
    popd >nul
    exit /b 3
)

set "DIRTY="
git diff --quiet --ignore-submodules --
if errorlevel 1 set "DIRTY=1"
git diff --cached --quiet --ignore-submodules --
if errorlevel 1 set "DIRTY=1"
for /f "delims=" %%A in ('git ls-files --others --exclude-standard') do set "DIRTY=1"
if defined DIRTY (
    echo ERROR: refusing to build version %V% from a dirty Git worktree.
    echo Commit all intended source and validation changes first.
    git status --short
    popd >nul
    exit /b 4
)

set "TAG=v%V%"
set "TAG_TYPE="
for /f "delims=" %%A in ('git cat-file -t "refs/tags/%TAG%" 2^>nul') do set "TAG_TYPE=%%A"
if /i not "!TAG_TYPE!"=="tag" (
    echo ERROR: annotated tag %TAG% does not exist.
    echo Create it only after the release commit: git tag -a %TAG% -m "VASIMR %V%"
    popd >nul
    exit /b 5
)

set "GIT_COMMIT="
set "TAG_COMMIT="
set "TAG_OBJECT="
for /f "delims=" %%A in ('git rev-parse HEAD') do set "GIT_COMMIT=%%A"
for /f "delims=" %%A in ('git rev-list -n 1 "%TAG%"') do set "TAG_COMMIT=%%A"
for /f "delims=" %%A in ('git rev-parse "refs/tags/%TAG%"') do set "TAG_OBJECT=%%A"
if /i not "!GIT_COMMIT!"=="!TAG_COMMIT!" (
    echo ERROR: HEAD !GIT_COMMIT! is not the commit tagged by %TAG% ^(!TAG_COMMIT!^).
    popd >nul
    exit /b 6
)

if "%DEBUG%"=="1" (
    set "ARTIFACT_STEM=%V%-debug"
) else (
    set "ARTIFACT_STEM=%V%"
)
set "EXE=%ROOT%bin\!ARTIFACT_STEM!.exe"
rem Build directly at the immutable final path. Windows VerifiedAndReputable
rem attaches an OS-managed trust EA to output created by the trusted compiler;
rem cmd.exe "move" from tmp to bin purges that EA and Device Guard then rejects
rem the otherwise identical unsigned local executable. The existence checks
rem below still prevent overwrite, and failure paths remove partial artifacts.
set "BUILD_EXE=!EXE!"
set "MANIFEST=%ROOT%bin\!ARTIFACT_STEM!.build.txt"
set "MANIFEST_TMP=%ROOT%tmp\!ARTIFACT_STEM!.build.tmp"
if exist "!EXE!" (
    echo ERROR: immutable release executable already exists: !EXE!
    echo Bump the patch version instead of overwriting it.
    popd >nul
    exit /b 7
)
if exist "!MANIFEST!" (
    echo ERROR: immutable release manifest already exists: !MANIFEST!
    echo Bump the patch version instead of overwriting it.
    popd >nul
    exit /b 7
)
if exist "!BUILD_EXE!" del /q "!BUILD_EXE!" >nul 2>&1
if exist "!MANIFEST_TMP!" del /q "!MANIFEST_TMP!" >nul 2>&1

if "%DEBUG%"=="1" (
    rem Do not add /fpe-all:0; MKL/PARDISO internals may raise benign FP flags.
    rem /check:noarg_temp_created suppresses harmless temporary-array diagnostics.
    set "BUILD_TYPE=debug"
    set "DBGFLAGS=/Od /debug:full /check:all /check:noarg_temp_created"
) else (
    set "BUILD_TYPE=release"
    set "DBGFLAGS=/O2"
)
set "COMMON_FLAGS=/traceback /Qopenmp"

set "VS2022INSTALLDIR=C:\Program Files\Microsoft Visual Studio\18\Community"
call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat"
if errorlevel 1 (
    echo ERROR: failed to load the Intel oneAPI environment.
    popd >nul
    exit /b 8
)

set "IFX_PATH="
for /f "delims=" %%A in ('where ifx 2^>nul') do if not defined IFX_PATH set "IFX_PATH=%%A"
set "IFX_VERSION="
for /f "delims=" %%A in ('ifx --version 2^>nul') do if not defined IFX_VERSION set "IFX_VERSION=%%A"
set "BUILD_UTC="
for /f "delims=" %%A in ('powershell -NoProfile -Command "(Get-Date).ToUniversalTime().ToString('yyyy-MM-ddTHH:mm:ss.fffZ')"') do set "BUILD_UTC=%%A"
echo [compile1.bat] %BUILD_TYPE% build %TAG% at !GIT_COMMIT!
echo [compile1.bat] output: !EXE!

pushd "%ROOT%src" >nul
ifx !COMMON_FLAGS! !DBGFLAGS! platform\windows.f90 hypic.f90 fun_b0.f90 fun_record_display.f90 fun_grid.f90 fun_ini.f90 fun_antenna_irf.f90 fun_particles.f90 fun_mcc.f90 fun_zeta.f90 fun_fdfd.f90 fun_quanbo_cyl.f90 /Qmkl /object:..\tmp\ /module:..\tmp\ -o "!BUILD_EXE!" /link /STACK:500000000
set "BUILD_RC=!ERRORLEVEL!"
popd >nul
if not "!BUILD_RC!"=="0" (
    if exist "!BUILD_EXE!" del /q "!BUILD_EXE!" >nul 2>&1
    echo ERROR: ifx failed with exit code !BUILD_RC!; no release artifact was retained.
    popd >nul
    exit /b !BUILD_RC!
)

set "HYPIC_EXE_PATH=!BUILD_EXE!"
set "EXE_SHA256="
for /f "delims=" %%A in ('powershell -NoProfile -Command "(Get-FileHash -LiteralPath $env:HYPIC_EXE_PATH -Algorithm SHA256).Hash.ToLowerInvariant()"') do set "EXE_SHA256=%%A"
if not defined EXE_SHA256 (
    del /q "!BUILD_EXE!" >nul 2>&1
    echo ERROR: could not compute the executable SHA256; release artifact removed.
    popd >nul
    exit /b 9
)

> "!MANIFEST_TMP!" (
    echo schema=1
    echo version=%V%
    echo tag=%TAG%
    echo tag_object=!TAG_OBJECT!
    echo commit=!GIT_COMMIT!
    echo exe_sha256=!EXE_SHA256!
    echo build_type=!BUILD_TYPE!
    echo compiler=!IFX_PATH!
    echo compiler_version=!IFX_VERSION!
    echo compiler_flags=!COMMON_FLAGS! !DBGFLAGS! /Qmkl /link /STACK:500000000
    echo built_utc=!BUILD_UTC!
)
move "!MANIFEST_TMP!" "!MANIFEST!" >nul
if errorlevel 1 (
    del /q "!EXE!" >nul 2>&1
    if exist "!MANIFEST_TMP!" del /q "!MANIFEST_TMP!" >nul 2>&1
    echo ERROR: could not finalize the build manifest; release artifact removed.
    popd >nul
    exit /b 10
)
attrib +R "!EXE!" >nul
attrib +R "!MANIFEST!" >nul

echo [compile1.bat] PASS version=%V%
echo [compile1.bat] PASS tag=%TAG%
echo [compile1.bat] PASS tag_object=!TAG_OBJECT!
echo [compile1.bat] PASS commit=!GIT_COMMIT!
echo [compile1.bat] PASS exe_sha256=!EXE_SHA256!
echo [compile1.bat] manifest=!MANIFEST!
popd >nul
exit /b 0

@echo off
setlocal EnableExtensions EnableDelayedExpansion

set "ROOT=%~dp0"
set "CASE_NAME=%~1"
set "PREFLIGHT_ONLY=0"
if not defined CASE_NAME (
    echo Usage: run.bat X.Y.Z@N [--preflight-only]
    exit /b 2
)
if not "%~2"=="" (
    if /i "%~2"=="--preflight-only" (
        set "PREFLIGHT_ONLY=1"
    ) else (
        echo ERROR: the only optional argument is --preflight-only.
        exit /b 2
    )
)
if not "%~3"=="" (
    echo ERROR: too many arguments.
    exit /b 2
)

set "HYPIC_CASE_REQUEST=%CASE_NAME%"
powershell -NoProfile -Command "if ($env:HYPIC_CASE_REQUEST -match '^\d+\.\d+\.\d+@[1-9]\d*$') { exit 0 } else { exit 1 }" >nul 2>&1
if errorlevel 1 (
    echo ERROR: case name must have the X.Y.Z@N form with N greater than zero.
    exit /b 2
)

for /f "tokens=1,2 delims=@" %%A in ("%CASE_NAME%") do (
    set "VERSION=%%A"
    set "CASE_NUMBER=%%B"
)

set "EXE=%ROOT%bin\%VERSION%.exe"
set "MANIFEST=%ROOT%bin\%VERSION%.build.txt"
if not exist "!EXE!" (
    echo ERROR: release executable not found: !EXE!
    exit /b 3
)
if not exist "!MANIFEST!" (
    echo ERROR: release build manifest not found: !MANIFEST!
    exit /b 3
)

set "MF_SCHEMA="
set "MF_VERSION="
set "MF_TAG="
set "MF_TAG_OBJECT="
set "MF_COMMIT="
set "MF_EXE_SHA256="
set "MF_BUILD_TYPE="
for /f "usebackq tokens=1,* delims==" %%A in ("!MANIFEST!") do (
    if /i "%%A"=="schema" set "MF_SCHEMA=%%B"
    if /i "%%A"=="version" set "MF_VERSION=%%B"
    if /i "%%A"=="tag" set "MF_TAG=%%B"
    if /i "%%A"=="tag_object" set "MF_TAG_OBJECT=%%B"
    if /i "%%A"=="commit" set "MF_COMMIT=%%B"
    if /i "%%A"=="exe_sha256" set "MF_EXE_SHA256=%%B"
    if /i "%%A"=="build_type" set "MF_BUILD_TYPE=%%B"
)

if not "!MF_SCHEMA!"=="1" (
    echo ERROR: unsupported or incomplete build manifest schema in !MANIFEST!.
    exit /b 4
)
if /i not "!MF_VERSION!"=="!VERSION!" (
    echo ERROR: case version !VERSION! does not match manifest version !MF_VERSION!.
    exit /b 4
)
if /i not "!MF_TAG!"=="v!VERSION!" (
    echo ERROR: manifest tag !MF_TAG! does not match expected v!VERSION!.
    exit /b 4
)
if /i not "!MF_BUILD_TYPE!"=="release" (
    echo ERROR: runnable cases require a release build; manifest says !MF_BUILD_TYPE!.
    exit /b 4
)
if not defined MF_COMMIT (
    echo ERROR: build manifest has no Git commit.
    exit /b 4
)
if not defined MF_EXE_SHA256 (
    echo ERROR: build manifest has no executable SHA256.
    exit /b 4
)

set "HYPIC_EXE_PATH=!EXE!"
set "ACTUAL_EXE_SHA256="
for /f "delims=" %%A in ('powershell -NoProfile -Command "(Get-FileHash -LiteralPath $env:HYPIC_EXE_PATH -Algorithm SHA256).Hash.ToLowerInvariant()"') do set "ACTUAL_EXE_SHA256=%%A"
if /i not "!ACTUAL_EXE_SHA256!"=="!MF_EXE_SHA256!" (
    echo ERROR: executable SHA256 does not match its immutable build manifest.
    echo expected=!MF_EXE_SHA256!
    echo actual  =!ACTUAL_EXE_SHA256!
    exit /b 5
)

set "TAG_COMMIT="
set "TAG_OBJECT="
rem %~dp0 ends in a backslash.  Passing that value as the final character of
rem a quoted argv item makes the Windows C runtime escape the closing quote.
rem Appending a dot preserves the same directory without a trailing slash.
set "GIT_ROOT=%ROOT%."
for /f "delims=" %%A in ('git -C "!GIT_ROOT!" rev-list -n 1 "!MF_TAG!" 2^>nul') do set "TAG_COMMIT=%%A"
for /f "delims=" %%A in ('git -C "!GIT_ROOT!" rev-parse "refs/tags/!MF_TAG!" 2^>nul') do set "TAG_OBJECT=%%A"
if /i not "!TAG_COMMIT!"=="!MF_COMMIT!" (
    echo ERROR: Git tag !MF_TAG! no longer resolves to manifest commit !MF_COMMIT!.
    echo expected=!MF_COMMIT!
    echo actual  =!TAG_COMMIT!
    exit /b 6
)
if /i not "!TAG_OBJECT!"=="!MF_TAG_OBJECT!" (
    echo ERROR: annotated Git tag object !MF_TAG! does not match the build manifest.
    echo expected=!MF_TAG_OBJECT!
    echo actual  =!TAG_OBJECT!
    exit /b 6
)

set "HYPIC_CONFIG_PATH=%ROOT%config.json"
set "NML_DIR="
for /f "usebackq delims=" %%A in (`powershell -NoProfile -Command "(Get-Content -LiteralPath $env:HYPIC_CONFIG_PATH -Raw | ConvertFrom-Json).nmlDir"`) do set "NML_DIR=%%A"
if not defined NML_DIR (
    echo ERROR: could not read nmlDir from %ROOT%config.json.
    exit /b 7
)
set "NML_PATH=!NML_DIR!!CASE_NAME!.nml"
if not exist "!NML_PATH!" (
    echo ERROR: NML not found: !NML_PATH!
    exit /b 7
)

rem PowerShell is part of the supported Windows runtime, so launching a solver
rem does not depend on whichever Python happens to be on the interactive PATH.
rem The offline Python checker implements the same policy for matrix audits.
powershell -NoProfile -ExecutionPolicy Bypass -File "%ROOT%src\check_nml_case_isolation.ps1" -NmlPath "!NML_PATH!" -CaseName "!CASE_NAME!" -RequireNewOutput
if errorlevel 1 (
    echo ERROR: NML isolation/new-output gate failed; solver was not started.
    exit /b 8
)

set "HYPIC_RESOURCE_HASH_PREFLIGHT="
set "HYPIC_B0_RESOURCE_SHA256="
set "HYPIC_KAP_RESOURCE_SHA256="
set "HYPIC_PLASMA_LOAD_RESOURCE_SHA256="
set "HYPIC_QUANBO_FIT_SHA256="
set "HYPIC_QUANBO_LEVEL3_DEFAULT_FIT_PATH="
set "HYPIC_QUANBO_ELECTRON_FIT_SHA256="
set "HYPIC_DEV_FDFD_DENSITY_SNAPSHOT_SHA256="
set "HYPIC_DEV_FDFD_TEMPERATURE_SNAPSHOT_SHA256="
set "HYPIC_DEV_FDFD_VELOCITY_SNAPSHOT_SHA256="
for /f "usebackq tokens=1,* delims==" %%A in (`powershell -NoProfile -ExecutionPolicy Bypass -File "%ROOT%src\get_nml_resource_hashes.ps1" -NmlPath "!NML_PATH!" -BuildCommit "!MF_COMMIT!"`) do set "%%A=%%B"
if /i not "!HYPIC_RESOURCE_HASH_PREFLIGHT!"=="PASS" (
    echo ERROR: external resource hash/shape preflight failed.
    exit /b 9
)
if not defined HYPIC_B0_RESOURCE_SHA256 (
    echo ERROR: could not hash the B0 resource declared by the NML.
    exit /b 9
)
if not defined HYPIC_KAP_RESOURCE_SHA256 (
    echo ERROR: could not hash the k_parallel resource declared by the NML.
    exit /b 9
)
if not defined HYPIC_PLASMA_LOAD_RESOURCE_SHA256 (
    echo ERROR: could not hash the plasma-profile resource declared by the NML.
    exit /b 9
)

set "HYPIC_NML_PATH=!NML_PATH!"
set "HYPIC_NML_SHA256="
for /f "delims=" %%A in ('powershell -NoProfile -Command "(Get-FileHash -LiteralPath $env:HYPIC_NML_PATH -Algorithm SHA256).Hash.ToLowerInvariant()"') do set "HYPIC_NML_SHA256=%%A"
set "HYPIC_MANIFEST_PATH=!MANIFEST!"
set "HYPIC_MANIFEST_SHA256="
for /f "delims=" %%A in ('powershell -NoProfile -Command "(Get-FileHash -LiteralPath $env:HYPIC_MANIFEST_PATH -Algorithm SHA256).Hash.ToLowerInvariant()"') do set "HYPIC_MANIFEST_SHA256=%%A"
if not defined HYPIC_NML_SHA256 (
    echo ERROR: could not compute the NML SHA256.
    exit /b 9
)
if not defined HYPIC_MANIFEST_SHA256 (
    echo ERROR: could not compute the build-manifest SHA256.
    exit /b 9
)

set "HYPIC_BUILD_VERSION=!MF_VERSION!"
set "HYPIC_BUILD_TAG=!MF_TAG!"
set "HYPIC_BUILD_COMMIT=!MF_COMMIT!"
set "HYPIC_EXE_SHA256=!MF_EXE_SHA256!"
set "HYPIC_BUILD_TYPE=!MF_BUILD_TYPE!"
set "HYPIC_CASE_NAME=!CASE_NAME!"

if not defined OMP_NUM_THREADS set "OMP_NUM_THREADS=24"
if not defined MKL_NUM_THREADS set "MKL_NUM_THREADS=1"
if not defined OMP_DYNAMIC set "OMP_DYNAMIC=FALSE"
if not defined MKL_DYNAMIC set "MKL_DYNAMIC=FALSE"
if not defined OMP_PROC_BIND set "OMP_PROC_BIND=close"
if not defined OMP_PLACES set "OMP_PLACES=cores"
if not defined KMP_BLOCKTIME set "KMP_BLOCKTIME=0"

echo [run.bat] case=!CASE_NAME!
echo [run.bat] tag=!HYPIC_BUILD_TAG!
echo [run.bat] commit=!HYPIC_BUILD_COMMIT!
echo [run.bat] exe_sha256=!HYPIC_EXE_SHA256!
echo [run.bat] nml_sha256=!HYPIC_NML_SHA256!
echo [run.bat] b0_resource_sha256=!HYPIC_B0_RESOURCE_SHA256!
echo [run.bat] kap_resource_sha256=!HYPIC_KAP_RESOURCE_SHA256!
echo [run.bat] plasma_load_resource_sha256=!HYPIC_PLASMA_LOAD_RESOURCE_SHA256!
if defined HYPIC_QUANBO_FIT_SHA256 echo [run.bat] quanbo_fit_sha256=!HYPIC_QUANBO_FIT_SHA256!
if defined HYPIC_QUANBO_ELECTRON_FIT_SHA256 echo [run.bat] quanbo_electron_fit_sha256=!HYPIC_QUANBO_ELECTRON_FIT_SHA256!
if defined HYPIC_DEV_FDFD_DENSITY_SNAPSHOT_SHA256 echo [run.bat] dev_fdfd_density_snapshot_sha256=!HYPIC_DEV_FDFD_DENSITY_SNAPSHOT_SHA256!
if defined HYPIC_DEV_FDFD_TEMPERATURE_SNAPSHOT_SHA256 echo [run.bat] dev_fdfd_temperature_snapshot_sha256=!HYPIC_DEV_FDFD_TEMPERATURE_SNAPSHOT_SHA256!
if defined HYPIC_DEV_FDFD_VELOCITY_SNAPSHOT_SHA256 echo [run.bat] dev_fdfd_velocity_snapshot_sha256=!HYPIC_DEV_FDFD_VELOCITY_SNAPSHOT_SHA256!
if "!PREFLIGHT_ONLY!"=="1" (
    echo [run.bat] preflight PASS; solver was not started.
    endlocal & exit /b 0
)
"!EXE!" "!NML_PATH!"
set "SOLVER_RC=!ERRORLEVEL!"
echo [run.bat] solver exit code=!SOLVER_RC!
endlocal & exit /b %SOLVER_RC%

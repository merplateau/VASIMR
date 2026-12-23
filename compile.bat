@echo off
setlocal EnableExtensions EnableDelayedExpansion

set "V="
set "DEBUG=0"

rem ---- parse args: -d/--debug enables debug build; the other arg is the version ----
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
set "V=%~1"
shift
goto parse
:after_parse

if "%DEBUG%"=="1" (
    rem 注：不加 /fpe-all:0 —— MKL(pardiso)内部的推测式浮点会误触发该陷阱
    rem 注：/check:noarg_temp_created 关掉"创建数组临时量"的刷屏警告(无害的性能提示)
    set "DBGFLAGS=/Od /debug:full /check:all /check:noarg_temp_created"
    echo [compile.bat] DEBUG build: !DBGFLAGS!
) else (
    set "DBGFLAGS=/O2"
    echo [compile.bat] RELEASE build: !DBGFLAGS!
)

set "VS2022INSTALLDIR=C:\Program Files\Microsoft Visual Studio\18\Community"

call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat"

cd /d "%~dp0src"

rem /traceback 始终启用：不影响优化、几乎零开销，崩溃时能打印出错的文件名+行号
ifx /traceback /Qopenmp !DBGFLAGS! platform\windows.f90 hypic.f90 fun_b0.f90 fun_record_display.f90 fun_grid.f90 fun_ini.f90 fun_antenna_irf.f90 fun_particles.f90 fun_mcc.f90 fun_zeta.f90 fun_fdfd.f90 fun_quanbo_cyl.f90 /Qmkl /object:..\tmp\ /module:..\tmp\ -o ..\bin\%V%.exe /link /STACK:500000000

endlocal

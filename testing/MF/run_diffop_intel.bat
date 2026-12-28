@echo off
rem Build and run the unit test of the generic difference operators (t_diffop.f90)
rem against an existing Intel (ifx, Ninja) CMake build of ModEM:
rem sg_diff_oper_generic.f90 is compiled on its own and replaces sg_diff_oper.f90
rem in the link (both define module sg_diff_oper).
rem   run_diffop_intel.bat <build dir> <cart|sph> <model.rho> <work dir>
setlocal
set "ONEAPI=C:\Program Files (x86)\Intel\oneAPI"
set "PATH=C:\Program Files (x86)\Microsoft Visual Studio\Installer;%PATH%"
where cl >nul 2>&1 || call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if not defined CMPLR_ROOT call "%ONEAPI%\compiler\latest\env\vars.bat" intel64 >nul
where ifx >nul 2>&1 || (echo ERROR: ifx not found & exit /b 1)
set "B=%~f1"
set "GEOM=%~2"
set "RHO=%~f3"
set "W=%~f4"
set "SRC=%~dp0..\.."
if not exist "%W%" mkdir "%W%"
set "DEFS="
if /i "%GEOM%"=="sph" set "DEFS=-DBUILD_SPHERICAL"
set "RSP=%W%\objs.rsp"
if exist "%RSP%" del "%RSP%"
for /d %%d in ("%B%\f90\CMakeFiles\Mod3DMT_*.dir") do set "ODIR=%%d"
for /f "delims=" %%f in ('dir /s /b "%ODIR%\*.obj"') do (
    if /i not "%%~nxf"=="Mod3DMT.f90.obj" if /i not "%%~nxf"=="sg_diff_oper.f90.obj" echo "%%f">>"%RSP%"
)
set "MKL=%ONEAPI%\mkl\latest\lib"
pushd "%W%"
ifx /nologo /fpp /O2 -threads -libs:dll /heap-arrays %DEFS% -I"%B%\f90\obj" /module:"%W%" ^
    /c "%SRC%\f90\FIELDS\FiniteDiff3D\sg_diff_oper_generic.f90" /Fo"%W%\sg_diff_oper_generic.obj" || goto :fail
ifx /nologo /fpp /O2 -threads -libs:dll /heap-arrays %DEFS% -I"%W%" -I"%B%\f90\obj" /module:"%W%" ^
    "%SRC%\testing\MF\t_diffop.f90" "%W%\sg_diff_oper_generic.obj" @"%RSP%" ^
    "%MKL%\mkl_intel_lp64.lib" "%MKL%\mkl_intel_thread.lib" "%MKL%\mkl_core.lib" ^
    "%ONEAPI%\compiler\latest\lib\libiomp5md.lib" user32.lib /Qopenmp /exe:"%W%\t_diffop.exe" || goto :fail
"%W%\t_diffop.exe" "%RHO%" %GEOM%
set "RC=%errorlevel%"
popd
exit /b %RC%
:fail
popd
exit /b 1

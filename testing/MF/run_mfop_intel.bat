@echo off
rem Build and run the operator test of the MF forward module (t_mfop.f90) against
rem an existing serial Intel (ifx, Ninja) CMake build of ModEM (MF: fused or
rem generic, Cartesian or spherical): the test is linked with all the objects of
rem the build but Mod3DMT.
rem   run_mfop_intel.bat <build dir> <cart|sph> <model.rho> <period> <work dir> [<ref.bin>]
rem writes <work dir>\mfop.bin; with ref.bin (from another build) compares to it.
setlocal
set "ONEAPI=C:\Program Files (x86)\Intel\oneAPI"
set "PATH=C:\Program Files (x86)\Microsoft Visual Studio\Installer;%PATH%"
where cl >nul 2>&1 || call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if not defined CMPLR_ROOT call "%ONEAPI%\compiler\latest\env\vars.bat" intel64 >nul
where ifx >nul 2>&1 || (echo ERROR: ifx not found & exit /b 1)
set "B=%~f1"
set "GEOM=%~2"
set "RHO=%~f3"
set "PER=%~4"
set "W=%~f5"
set "REF="
if not "%~6"=="" set "REF=%~f6"
set "SRC=%~dp0..\.."
if not exist "%W%" mkdir "%W%"
set "DEFS="
if /i "%GEOM%"=="sph" set "DEFS=-DBUILD_SPHERICAL"
set "RSP=%W%\objs.rsp"
if exist "%RSP%" del "%RSP%"
for /d %%d in ("%B%\f90\CMakeFiles\Mod3DMT_*.dir") do set "ODIR=%%d"
for /f "delims=" %%f in ('dir /s /b "%ODIR%\*.obj"') do (
    if /i not "%%~nxf"=="Mod3DMT.f90.obj" echo "%%f">>"%RSP%"
)
set "MKL=%ONEAPI%\mkl\latest\lib"
pushd "%W%"
ifx /nologo /fpp /O2 -threads -libs:dll /heap-arrays %DEFS% -I"%B%\f90\obj" /module:"%W%" ^
    "%SRC%\testing\MF\t_mfop.f90" @"%RSP%" ^
    "%MKL%\mkl_intel_lp64.lib" "%MKL%\mkl_intel_thread.lib" "%MKL%\mkl_core.lib" ^
    "%ONEAPI%\compiler\latest\lib\libiomp5md.lib" user32.lib /Qopenmp /exe:"%W%\t_mfop.exe" || goto :fail
if defined REF (
    "%W%\t_mfop.exe" "%RHO%" %PER% mfop.bin "%REF%"
) else (
    "%W%\t_mfop.exe" "%RHO%" %PER% mfop.bin
)
set "RC=%errorlevel%"
popd
exit /b %RC%
:fail
popd
exit /b 1

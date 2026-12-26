@echo off
rem Build a unit-test program against an existing Intel (ifx, Ninja) CMake build
rem of spherical ModEM: uses its module files (f90\obj) and links all of its
rem objects except the main program.
rem   build_unit_intel.bat <cmake build dir> <prog.f90> <out exe>
setlocal
set "ONEAPI=C:\Program Files (x86)\Intel\oneAPI"
set "PATH=C:\Program Files (x86)\Microsoft Visual Studio\Installer;%PATH%"
where cl >nul 2>&1 || call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
rem (test the variables, not the PATH: from Git Bash, /usr/bin/link and an ifx on
rem  the PATH are found without the MSVC and ifx environments being set)
if not defined CMPLR_ROOT call "%ONEAPI%\compiler\latest\env\vars.bat" intel64 >nul
where ifx >nul 2>&1 || (echo ERROR: ifx not found & exit /b 1)
set "B=%~f1"
set "PROG=%~f2"
set "OUT=%~f3"
set "OUTDIR=%~dp3"
set "RSP=%OUTDIR%objs.rsp"
if exist "%RSP%" del "%RSP%"
rem (for /r does not take a loop variable as its root: list with dir instead)
for /d %%d in ("%B%\f90\CMakeFiles\Mod3DMT_*.dir") do set "ODIR=%%d"
for /f "delims=" %%f in ('dir /s /b "%ODIR%\*.obj"') do (
    if /i not "%%~nxf"=="Mod3DMT.f90.obj" echo "%%f">>"%RSP%"
)
set "MKL=%ONEAPI%\mkl\latest\lib"
rem compile in the output directory: ifx writes the object and module files there
pushd "%OUTDIR%"
ifx /nologo /fpp /O3 /DNDEBUG -threads -libs:dll /heap-arrays -DBUILD_SPHERICAL ^
    -I"%B%\f90\obj" "%PROG%" @"%RSP%" ^
    "%MKL%\mkl_intel_lp64.lib" "%MKL%\mkl_intel_thread.lib" "%MKL%\mkl_core.lib" ^
    "%ONEAPI%\compiler\latest\lib\libiomp5md.lib" user32.lib /Qopenmp /exe:"%OUT%"
set "RC=%errorlevel%"
popd
exit /b %RC%

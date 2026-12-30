@echo off
rem Build ModEM natively on Windows with Intel ifx (+ Intel MPI) using Ninja.
rem
rem Usage: build_intel.bat <ModEM source root> <build root> config [config ...]
rem   configs: cart sph sph-dbg cart-mpi sph-mpi
rem Each config builds into <build root>\intel-<config>\ .
rem FORM=MF/SP/SP2 (environment; default SP2) picks the forward formulation; MF and SP
rem build into <build root>\intel-<mf/sp>-<config>\ (Mod3DMT_MF.exe, Mod3DMT_SP.exe, ...).
rem FORM=MFG is MF with the generic operator in grid elements (-DMF_GENERIC=ON), into
rem <build root>\intel-mfg-<config>\ (spherical MF uses it always).
rem ISIGN=+1 (environment) builds the time convention exp(+i omega t) (-DISIGN_PLUS=ON);
rem the default -1 passes -DISIGN_PLUS=OFF, so a reused build directory is never left at +1.
rem Requires Intel oneAPI (setvars.bat) and Visual Studio 2022 (bundled CMake + Ninja).
setlocal
rem Environment: MSVC linker (vcvars64), then the ifx and Intel MPI component scripts.
rem (The umbrella setvars.bat fails on this machine with "'vars.bat' is not recognized";
rem  the per-component env\vars.bat scripts work.) Must run before delayed expansion.
set "ONEAPI=C:\Program Files (x86)\Intel\oneAPI"
set "PATH=C:\Program Files (x86)\Microsoft Visual Studio\Installer;%PATH%"
where link >nul 2>&1 || call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
where ifx >nul 2>&1 || call "%ONEAPI%\compiler\latest\env\vars.bat" intel64 >nul
where mpiexec >nul 2>&1 || call "%ONEAPI%\mpi\latest\env\vars.bat" >nul
where ifx >nul 2>&1 || (echo ERROR: ifx not found & exit /b 1)
setlocal EnableDelayedExpansion
set "SRC=%~f1"
set "ROOT=%~f2"
shift & shift
set "VSCM=C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\IDE\CommonExtensions\Microsoft\CMake"
set "PATH=%VSCM%\CMake\bin;%VSCM%\Ninja;%PATH%"
if not exist "%ROOT%" mkdir "%ROOT%"
if not defined FORM set "FORM=SP2"
set "FTAG="
if /i "%FORM%"=="MF" set "FTAG=mf-"
if /i "%FORM%"=="SP" set "FTAG=sp-"
set "FFORM=%FORM%"
set "GEN="
if /i "%FORM%"=="MFG" (set "FTAG=mfg-" & set "FFORM=MF" & set "GEN=-DMF_GENERIC=ON")
if not defined ISIGN set "ISIGN=-1"
set "ISIGNOPT="
if "%ISIGN%"=="+1" set "ISIGNOPT=-DISIGN_PLUS=ON"
if "%ISIGN%"=="1" set "ISIGNOPT=-DISIGN_PLUS=ON"
if "%ISIGN%"=="-1" set "ISIGNOPT=-DISIGN_PLUS=OFF"
if not defined ISIGNOPT (echo ERROR: ISIGN must be +1 or -1 & exit /b 1)
set "GEN=%GEN% %ISIGNOPT%"

:loop
if "%~1"=="" goto :done
set "CFG=%~1"
set "B=%ROOT%\intel-%FTAG%%CFG%"
set "COMMON=-G Ninja -DFORWARD_FORMULATION=%FFORM% %GEN% -DMODEM_BUILD_DIMS=3D -DBUILD_GPU=OFF -DBUILD_HDF5=OFF -DCMAKE_Fortran_COMPILER=ifx"
if "%CFG%"=="cart"     set "OPTS=-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=OFF"
if "%CFG%"=="sph"      set "OPTS=-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=OFF -DBUILD_SPHERICAL=ON -DFORCE_SPHERICAL=ON"
if "%CFG%"=="sph-dbg"  set "OPTS=-DCMAKE_BUILD_TYPE=Debug -DBUILD_MPI=OFF -DBUILD_SPHERICAL=ON -DFORCE_SPHERICAL=ON -DCMAKE_Fortran_FLAGS_DEBUG="/Od /Zi /check:all /fpe:0 /traceback""
if "%CFG%"=="cart-mpi" set "OPTS=-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=ON"
if "%CFG%"=="sph-mpi"  set "OPTS=-DCMAKE_BUILD_TYPE=Release -DBUILD_MPI=ON -DBUILD_SPHERICAL=ON -DFORCE_SPHERICAL=ON"
echo === [intel-%FTAG%%CFG%] configure
cmake -S "%SRC%" -B "%B%" %COMMON% !OPTS! > "%B%.configure.log" 2>&1 || (type "%B%.configure.log" & exit /b 1)
echo === [intel-%FTAG%%CFG%] build
cmake --build "%B%" > "%B%.build.log" 2>&1 || (findstr /i /c:"error" "%B%.build.log" & exit /b 1)
dir /b "%B%\Mod3DMT_*.exe"
shift
goto :loop
:done
endlocal

@echo off
rem ============================================================================
rem Builds dist_hidden\nartfem_strains.exe with Nuitka.
rem Nuitka compiles every module (nartfem\ and the app) to NATIVE machine code,
rem so the .exe contains no Python source and no .pyc bytecode: the student
rem cannot read or decompile the engine. The build is slower than PyInstaller
rem (5-15 min) and needs internet the first time.
rem
rem Needs Python 3.10+ from python.org ("Add python.exe to PATH" ticked).
rem ============================================================================
cd /d "%~dp0"
py -3 -m venv .build_venv_nuitka || goto :err
call .build_venv_nuitka\Scripts\activate.bat || goto :err
python -m pip install --upgrade pip || goto :err
python -m pip install numpy "scipy>=1.13" nuitka || goto :err

python -m nuitka --onefile --assume-yes-for-downloads ^
  --include-package=nartfem ^
  --include-module=nartfem_strains ^
  --include-module=app_page ^
  --include-module=app_examples ^
  --windows-console-mode=force ^
  --output-dir=build_nuitka ^
  --output-filename=nartfem_strains.exe ^
  --remove-output ^
  app.py || goto :err

if not exist dist_hidden mkdir dist_hidden
copy /y build_nuitka\nartfem_strains.exe dist_hidden\ >nul
echo.
echo Checking the packaged program (runs every example once) ...
dist_hidden\nartfem_strains.exe --selftest || goto :err
copy /y HOW_TO_USE.txt dist_hidden\ >nul
if not exist dist_hidden\examples mkdir dist_hidden\examples
copy /y examples\*.json dist_hidden\examples\ >nul
echo.
echo Done. The code is compiled to native machine code - no .py inside.
echo Give the student the contents of: %cd%\dist_hidden
pause
exit /b 0
:err
echo.
echo The build failed - see the message above.
pause
exit /b 1

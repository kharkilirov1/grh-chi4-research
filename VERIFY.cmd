@echo off
setlocal
cd /d "%~dp0"
where py >nul 2>nul
if %ERRORLEVEL% EQU 0 (
  py -3 scripts\bootstrap.py --setup --verify
) else (
  python scripts\bootstrap.py --setup --verify
)
if errorlevel 1 (
  echo Verification did not finish successfully. See the error and verification logs.
  pause
  exit /b 1
)
echo Verification completed. This checks conditional lemmas and finite models; it is not a GRH proof.
pause


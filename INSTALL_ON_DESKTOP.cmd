@echo off
setlocal
cd /d "%~dp0"
where py >nul 2>nul
if %ERRORLEVEL% EQU 0 (
  py -3 scripts\bootstrap.py --install-desktop
) else (
  python scripts\bootstrap.py --install-desktop
)
if errorlevel 1 (
  echo Installation did not finish. See the error above.
  pause
  exit /b 1
)
echo Project copied and source hashes verified. Run VERIFY.cmd in the Desktop project.
pause


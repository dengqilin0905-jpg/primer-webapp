@echo off
setlocal DisableDelayedExpansion
set "PYTHONHOME="
set "PYTHONPATH="
set "PYTHONNOUSERSITE=1"
set "PYTHONUTF8=1"
set "APP_MODE=local"
set "PYTHON=%~dp0runtime\python.exe"
if not exist "%PYTHON%" set "PYTHON=%~dp0.venv\Scripts\python.exe"
if not exist "%PYTHON%" (
  echo Python runtime missing. Extract the complete Windows ZIP or see docs\INSTALLATION.md.
  pause
  exit /b 1
)

pushd "%~dp0" || exit /b 1
"%PYTHON%" -B -c "import primer_webapp, streamlit, sqlite3"
if errorlevel 1 (
  popd
  echo Startup check failed. Extract a fresh copy of the ZIP or reinstall the locked dependencies.
  pause
  exit /b 1
)

"%PYTHON%" -B scripts\windows_start.py
set "STATUS=%ERRORLEVEL%"
popd
if not "%STATUS%"=="0" (
  echo Primer WebApp stopped with an error. If port 8501 is busy, close the other local instance and retry.
  pause
)
exit /b %STATUS%

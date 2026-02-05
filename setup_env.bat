@echo off
REM ============================================
REM Protein Stability Pipeline - Environment Setup
REM ============================================

echo.
echo ========================================
echo Setting up Python Virtual Environment
echo ========================================
echo.

REM Check if Python is available (try 'py' first, then 'python')
py --version >nul 2>&1
if errorlevel 1 (
    python --version >nul 2>&1
    if errorlevel 1 (
        echo ERROR: Python not found in PATH
        echo Please install Python 3.11 and add to PATH
        pause
        exit /b 1
    )
    set PYCMD=python
) else (
    set PYCMD=py
)

echo Using: %PYCMD%

REM Create virtual environment
echo Creating virtual environment...
%PYCMD% -m venv venv

if not exist "venv\Scripts\activate.bat" (
    echo ERROR: Failed to create virtual environment
    pause
    exit /b 1
)

echo.
echo Virtual environment created successfully!
echo.

REM Activate and install
echo Activating environment and installing dependencies...
call venv\Scripts\activate.bat

echo.
echo Upgrading pip...
python -m pip install --upgrade pip

echo.
echo Installing requirements...
pip install -r requirements.txt

if errorlevel 1 (
    echo.
    echo WARNING: Some packages may have failed to install
    echo Please check the output above
) else (
    echo.
    echo ========================================
    echo SUCCESS! All dependencies installed
    echo ========================================
)

echo.
echo ----------------------------------------
echo To activate the environment, run:
echo   venv\Scripts\activate.bat
echo.
echo Then run the pipeline:
echo   python run_all.py
echo ----------------------------------------
echo.

pause

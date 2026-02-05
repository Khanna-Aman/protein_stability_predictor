#!/bin/bash
# ============================================
# Protein Stability Pipeline - Environment Setup
# ============================================

echo ""
echo "========================================"
echo "Setting up Python Virtual Environment"
echo "========================================"
echo ""

# Check Python
if ! command -v python3 &> /dev/null; then
    echo "ERROR: Python3 not found"
    echo "Please install Python 3.11+"
    exit 1
fi

# Create venv
echo "Creating virtual environment..."
python3 -m venv venv

if [ ! -f "venv/bin/activate" ]; then
    echo "ERROR: Failed to create virtual environment"
    exit 1
fi

echo "Virtual environment created!"
echo ""

# Activate and install
echo "Activating and installing dependencies..."
source venv/bin/activate

echo "Upgrading pip..."
pip install --upgrade pip

echo ""
echo "Installing requirements..."
pip install -r requirements.txt

echo ""
echo "========================================"
echo "SUCCESS! Setup complete"
echo "========================================"
echo ""
echo "To activate: source venv/bin/activate"
echo "To run:      python run_all.py"
echo ""

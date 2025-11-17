#!/bin/bash

# =============================================================================
# MkDocs Documentation Setup Script
# For: Doxorubicin Meta-Analysis Pipeline
# =============================================================================

set -e  # Exit on error

echo "======================================"
echo "MkDocs Documentation Setup"
echo "======================================"

# Function to check if command exists
command_exists() {
    command -v "$1" >/dev/null 2>&1
}

# Check Python installation
if ! command_exists python3; then
    echo "❌ Python 3 is not installed. Please install Python 3.8+ first."
    exit 1
fi

echo "✓ Python 3 found: $(python3 --version)"

# Check pip installation
if ! command_exists pip3; then
    echo "❌ pip3 is not installed. Installing pip..."
    python3 -m ensurepip --default-pip
fi

echo "✓ pip3 found"

# Create virtual environment
echo ""
echo "Creating Python virtual environment..."
python3 -m venv venv
source venv/bin/activate

# Install MkDocs and dependencies
echo ""
echo "Installing MkDocs and dependencies..."
pip install --upgrade pip
pip install mkdocs==1.5.3
pip install mkdocs-material==9.4.14
pip install mkdocstrings==0.24.0
pip install mkdocstrings-python==1.7.5
pip install pymdown-extensions==10.5
pip install mkdocs-mermaid2-plugin==1.1.1

echo ""
echo "✓ All dependencies installed"

# Create directory structure if not exists
echo ""
echo "Setting up directory structure..."
mkdir -p docs/modules
mkdir -p docs/documentation
mkdir -p docs/reference
mkdir -p .github/workflows
mkdir -p MODULES

echo "✓ Directory structure created"

# Test MkDocs installation
echo ""
echo "Testing MkDocs installation..."
mkdocs --version

# Build documentation
echo ""
echo "Building documentation..."
mkdocs build

if [ $? -eq 0 ]; then
    echo "✓ Documentation built successfully!"
else
    echo "❌ Build failed. Please check error messages above."
    exit 1
fi

# Serve locally for preview
echo ""
echo "======================================"
echo "Setup Complete!"
echo "======================================"
echo ""
echo "To preview the documentation locally:"
echo "  $ mkdocs serve"
echo "  Then open http://127.0.0.1:8000 in your browser"
echo ""
echo "To deploy to GitHub Pages:"
echo "  $ mkdocs gh-deploy"
echo ""
echo "To activate virtual environment in future:"
echo "  $ source venv/bin/activate"
echo ""
echo "Would you like to preview the documentation now? (y/n)"
read -r response

if [[ "$response" =~ ^([yY][eE][sS]|[yY])$ ]]; then
    echo "Starting MkDocs server..."
    echo "Press Ctrl+C to stop the server"
    mkdocs serve
fi

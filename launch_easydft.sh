#!/bin/bash
# Launch EasyDFT GUI on Linux / macOS.
# Make executable once:  chmod +x launch_easydft.sh
# Then run:              ./launch_easydft.sh

set -e
cd "$(dirname "$0")"

if ! command -v python3 >/dev/null 2>&1; then
    echo "ERROR: python3 is not installed."
    echo "Install Python 3.10+ from https://python.org or your package manager."
    exit 1
fi

python3 -m pip install --quiet -r requirements.txt

echo "Starting EasyDFT GUI at http://localhost:8501 ..."
python3 -m easydft gui

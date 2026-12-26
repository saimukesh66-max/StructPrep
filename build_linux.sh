#!/bin/sh
set -e
cd "$(dirname "$0")"
python3 -c "import tkinter" || { echo "Install tkinter first: sudo apt install python3-tk python3-venv"; exit 1; }
python3 -m venv .venv
.venv/bin/pip install pyinstaller
.venv/bin/pyinstaller --noconfirm --onefile --windowed --name StructPrep --add-data "structprep.png:." structprep.py
mkdir -p "$HOME/.local/share/applications"
printf '[Desktop Entry]\nType=Application\nName=StructPrep\nExec="%s"\nIcon=%s\nTerminal=false\n' "$PWD/dist/StructPrep" "$PWD/structprep.png" > "$HOME/.local/share/applications/structprep.desktop"
echo "Done. Your app is dist/StructPrep"

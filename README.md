# StructPrep

A desktop tool for preparing protein structures, with care for metalloproteins and redox proteins.

## Features
- Fetch from RCSB PDB, PDBe or AlphaFold DB, or open `.pdb`, `.ent` and `.cif` files
- Shows title, molecule, source organism, expression host, method and resolution when the file has them
- Removes hydrogens, waters and chosen residues; keeps metal-bound waters by default
- Simple 3D view

## Run from source
Python 3.8+ with Tkinter: `python structprep.py`

## Build
Windows: `build_windows.bat`. Linux: `sh build_linux.sh`.

## Limits
Output is PDB format; only the first model of an mmCIF file is read. Check cleaned structures before use.

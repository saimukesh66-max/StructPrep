@echo off
cd /d "%~dp0"
set "PY=py -3"
%PY% -c "import sys; sys.exit(sys.version_info < (3, 8))" >nul 2>&1
if not errorlevel 1 goto build
set "PY=python"
%PY% -c "import sys; sys.exit(sys.version_info < (3, 8))" >nul 2>&1
if not errorlevel 1 goto build
echo Python 3.8 or newer was not found. Install it from python.org and run this again.
pause
exit /b 1
:build
%PY% --version
%PY% -m pip install --upgrade pyinstaller || goto fail
%PY% -m PyInstaller --noconfirm --onefile --windowed --name StructPrep --icon structprep.ico --add-data "structprep.png;." structprep.py || goto fail
set "PK=%CD%\dist\StructPrep.exe"
powershell -NoProfile -Command "$s=(New-Object -ComObject WScript.Shell).CreateShortcut([Environment]::GetFolderPath('Desktop')+'\StructPrep.lnk'); $s.TargetPath=$env:PK; $s.Save()"
echo.
echo Done. Your app is dist\StructPrep.exe
pause
exit /b 0
:fail
echo.
echo Build failed. See the messages above.
pause
exit /b 1

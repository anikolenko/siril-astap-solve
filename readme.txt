1. Requirements

Siril 1.4+ with Python scripting (sirilpy) enabled.
ASTAP installed (CLI/GUI binary + at least one star database, e.g., D50 or G05).
Python packages in Siril's Python environment: astropy (recommended for .fit.fz unpacking, FITS header cleanup, and WCS assembly) and tkinter (usually included with Python).


2. Installation

Linux
Install ASTAP and a star database (via .deb from the official ASTAP site or your distro package manager).

Save the script as siril_astap_solve.py in your Siril scripts directory, for example:
~/.local/share/siril/scripts/ or ~/siril/scripts/ (depending on your Siril configuration).

Ensure astropy is installed in the Python environment used by Siril:
python3 -m pip install --upgrade astropy

In Siril, open Scripts (or refresh the scripts list) and launch siril_astap_solve.py.

Windows

Install ASTAP (for example, to C:\Program Files\astap\astap.exe) and download a star database.
Save the script as siril_astap_solve.py in Siril's scripts folder, typically:
%APPDATA%\siril\scripts\ or %LOCALAPPDATA%\siril\scripts\ (check Preferences -> Scripts in Siril).

Install astropy into the Python interpreter used by Siril if it is not already installed.

Refresh scripts in Siril and run siril_astap_solve.py.


3. Usage
Open an image in Siril and start the script. Metadata (NAXIS1/NAXIS2, pixel size, focal length or WCS scale, and RA/Dec if present) is read automatically on startup.
Select the ASTAP executable via Browse... if not auto-detected (saved to ~/.config/siril_astap_solver.json / user config).

Check optics & coordinates:
Enter Focal length (mm) if missing from the FITS header.
Choose Pixel size (µm) or Sensor width (mm) — FOV height (deg) updates automatically.
Optionally fill RA (hours or deg) and Dec (deg) and lower Search radius (deg) for faster solving; leave blank for blind all-sky search (180°).

Click "Solve with ASTAP & Load":

The frame is saved to a temporary folder, unpacked if .fit.fz, and solved via ASTAP (-update).

The script rebuilds a clean FITS file with preserved metadata and WCS headers as <source_name>_solved.fit (or _solved.fit.fz if enabled) next to the original file, removes temporary files if Remove temporary files after loading is checked, and loads the solved image back into Siril.
# Siril -> ASTAP Plate Solver

A lightweight Python GUI wrapper (`sirilpy` + `tkinter`) for **Siril 1.4+** that automates FITS plate solving using the **ASTAP** CLI, preserves original FITS metadata, ensures FITS-compliant header alignment, and automatically reloads the solved image back into Siril.

## Features

- **Automatic Metadata Extraction**: Reads image dimensions, pixel size (`XPIXSZ` / `PIXSIZE1`), focal length (`FOCALLEN` or derived from existing WCS scale), and target coordinates (`RA` / `OBJCTRA`, `DEC` / `OBJCTDEC`) directly from the active FITS header on startup.
- **Compressed FITS Support**: Automatically unpacks `.fit.fz` / `.fits.fz` images for ASTAP and optionally saves solved 2D frames back as compressed `.fit.fz`.
- **Clean FITS Reconstruction**: Rebuilds a standard `PrimaryHDU` via `astropy.io.fits` so headers are strictly aligned to 2880-byte blocks, avoiding `VerifyWarning` or `load` errors caused by ASTAP's in-place header updates.
- **Non-Destructive Output**: Saves the solved frame next to the original file with a `_solved` suffix (e.g., `image_solved.fit`) and cleans up temporary files automatically.
- **Persistent Settings**: Remembers your ASTAP executable path, star database, search radius, downsample factor, and timeout across sessions.

---

## Requirements

- **Siril 1.4+** with Python scripting (`sirilpy`) enabled.
- **ASTAP** (CLI/GUI binary) + at least one star database (e.g., `D50`, `D80`, or `G05`).
- **Python packages** in Siril's Python environment:
  - `astropy` (for `.fit.fz` unpacking, FITS header assembly, and WCS writing)
  - `tkinter` (usually bundled with standard Python installations)

---

## Installation

### Linux

1. Install **ASTAP** and a star database via your distribution's package manager or from the [official ASTAP website](https://www.hnsky.org/astap.htm).
2. Save `siril_astap_solve.py` into your Siril scripts directory (check **Preferences -> Scripts** in Siril), typically:
   ```bash
   ~/.local/share/siril/scripts/
   # or
   ~/siril/scripts/
   ```
3. Ensure `astropy` is installed in the Python environment used by Siril:
   ```bash
   python3 -m pip install --upgrade astropy
   ```
4. In Siril, refresh the scripts list and launch `siril_astap_solve.py`.

### Windows

1. Install **ASTAP** (for example, to `C:\Program Files\astap\astap.exe`) and download a star database.
2. Save `siril_astap_solve.py` into your Siril scripts folder (check **Preferences -> Scripts** in Siril), typically:
   ```text
   %APPDATA%\siril\scripts\
   ```
3. Install `astropy` into the Python interpreter used by Siril if it is not already installed:
   ```powershell
   python -m pip install --upgrade astropy
   ```
4. Refresh scripts in Siril and launch `siril_astap_solve.py`.

---

## Usage

1. **Open an image in Siril** and launch `siril_astap_solve.py` from the **Scripts** menu. Available metadata is populated automatically on startup.
2. **Select the ASTAP binary** using **Browse...** if it was not auto-detected.
3. **Verify optics & coordinates**:
   - Enter **Focal length (mm)** if it is missing from the FITS header.
   - Choose **Pixel size (µm)** or **Sensor width (mm)** — **FOV height (deg)** updates automatically.
   - Optionally enter **RA** (`hours` or `deg`) and **Dec** (`deg`) and lower **Search radius (deg)** (e.g., `15`–`30°`) for faster localized solving, or leave them blank for a blind all-sky search (`180°`).
4. **Click "Solve with ASTAP & Load"**:
   - The active frame is exported to a temporary directory, unpacked if compressed, and solved via ASTAP (`-update`).
   - A clean FITS file with preserved metadata and WCS keywords is written next to the source image as `<source_name>_solved.fit` (or `_solved.fit.fz` if enabled).
   - Temporary files are removed (if enabled) and the solved image is loaded into Siril.

---

## Configuration

User preferences are stored automatically in:
- **Linux**: `~/.config/siril_astap_solver.json`
- **Windows**: `C:\Users\<Username>\.config\siril_astap_solver.json`
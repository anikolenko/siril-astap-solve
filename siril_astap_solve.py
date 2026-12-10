import json
import math
import os
import re
import shutil
import subprocess
import tempfile
import tkinter as tk
import warnings
from tkinter import filedialog, messagebox, ttk

import sirilpy as s

try:
    from astropy.io import fits
except ImportError:
    fits = None


CONFIG_PATH = os.path.join(
    os.path.expanduser("~"), ".config", "siril_astap_solver.json"
)

WCS_KEYS = (
    "CTYPE1",
    "CTYPE2",
    "CRPIX1",
    "CRPIX2",
    "CRVAL1",
    "CRVAL2",
    "CD1_1",
    "CD1_2",
    "CD2_1",
    "CD2_2",
    "PC1_1",
    "PC1_2",
    "PC2_1",
    "PC2_2",
    "CDELT1",
    "CDELT2",
    "CROTA1",
    "CROTA2",
    "RADECSYS",
    "EQUINOX",
    "A_ORDER",
    "B_ORDER",
    "AP_ORDER",
    "BP_ORDER",
)

COMPRESSION_KEYS = {
    "SIMPLE",
    "BITPIX",
    "NAXIS",
    "EXTEND",
    "XTENSION",
    "PCOUNT",
    "GCOUNT",
    "TFIELDS",
    "ZIMAGE",
    "ZTENSION",
    "ZBITPIX",
    "ZNAXIS",
    "ZNAXIS1",
    "ZNAXIS2",
    "ZCMPTYPE",
    "ZNAME1",
    "ZNAME2",
    "ZVAL1",
    "ZVAL2",
    "ZSCALE",
    "ZZERO",
}


def load_config() -> dict:
    default_cfg = {
        "astap_path": shutil.which("astap") or shutil.which("astap_cli") or "/usr/bin/astap",
        "database": "auto",
        "search_radius": "180",
        "downsample": "0",
        "timeout_sec": "360",
        "ra_unit": "hours",  # "hours" | "deg"
        "save_fz": False,
        "cleanup_temp": True,
    }
    if os.path.exists(CONFIG_PATH):
        try:
            with open(CONFIG_PATH, "r", encoding="utf-8") as f:
                data = json.load(f)
                default_cfg.update(data)
        except Exception:
            pass
    return default_cfg


def save_config(cfg: dict) -> None:
    try:
        os.makedirs(os.path.dirname(CONFIG_PATH), exist_ok=True)
        with open(CONFIG_PATH, "w", encoding="utf-8") as f:
            json.dump(cfg, f, indent=2, ensure_ascii=False)
    except Exception:
        pass


def parse_angle_value(raw: str) -> float | None:
    """Parses a number or string like 'HH MM SS' / '±DD MM SS' / 'HH:MM:SS'."""
    s_val = (raw or "").strip().replace(",", ".")
    if not s_val:
        return None
    try:
        return float(s_val)
    except ValueError:
        pass

    parts = [p for p in re.split(r"[:\s]+", s_val) if p]
    if len(parts) in (2, 3):
        try:
            sign = -1.0 if parts[0].startswith("-") else 1.0
            d = abs(float(parts[0]))
            m = float(parts[1])
            sec = float(parts[2]) if len(parts) == 3 else 0.0
            return sign * (d + m / 60.0 + sec / 3600.0)
        except ValueError:
            return None
    return None


def build_astap_coord_args(ra_raw: str, dec_raw: str, ra_unit: str) -> list[str]:
    """Returns ['-ra', ..., '-spd', ...] when RA and Dec are provided, or an empty list."""
    ra_val = parse_angle_value(ra_raw)
    dec_val = parse_angle_value(dec_raw)
    if ra_val is None or dec_val is None:
        return []

    if ra_unit == "deg":
        ra_hours = (ra_val % 360.0) / 15.0
    else:
        ra_hours = ra_val % 24.0

    dec_clamped = max(-90.0, min(90.0, dec_val))
    spd_deg = dec_clamped + 90.0
    return ["-ra", f"{ra_hours:.6f}", "-spd", f"{spd_deg:.6f}"]


def compute_fov_height_deg(
    focal_mm: float,
    width_px: int,
    height_px: int,
    pixel_um: float | None = None,
    sensor_width_mm: float | None = None,
) -> float:
    """Returns field-of-view height in degrees as expected by ASTAP (-fov)."""
    if focal_mm <= 0 or width_px <= 0 or height_px <= 0:
        return 0.0

    if pixel_um is not None and pixel_um > 0:
        arcsec_per_px = 206.264806247 * pixel_um / focal_mm
        return (arcsec_per_px * height_px) / 3600.0

    if sensor_width_mm is not None and sensor_width_mm > 0:
        sensor_height_mm = sensor_width_mm * (height_px / width_px)
        fov_rad = 2.0 * math.atan(sensor_height_mm / (2.0 * focal_mm))
        return math.degrees(fov_rad)

    return 0.0


def open_fits_quiet(path: str, mode: str = "readonly"):
    """Opens a FITS file while suppressing Astropy warnings."""
    ctx = warnings.catch_warnings()
    ctx.__enter__()
    warnings.simplefilter("ignore")
    hdul = fits.open(
        path,
        mode=mode,
        ignore_missing_end=True,
        output_verify="silentfix+ignore",
    )
    return ctx, hdul


def unpack_fz_to_fit(fz_path: str, out_fit_path: str) -> str:
    """Unpacks a compressed .fit.fz / .fits.fz into an uncompressed .fit for ASTAP."""
    if fits is None:
        raise RuntimeError("astropy.io.fits is required to unpack .fz files.")

    ctx, hdul = open_fits_quiet(fz_path)
    try:
        with hdul:
            primary_hdr = hdul[0].header.copy()
            img_hdu = next(
                (h for h in hdul if getattr(h, "data", None) is not None),
                None,
            )
            if img_hdu is None or img_hdu.data is None:
                raise RuntimeError("Could not find pixel array in compressed FITS file.")

            merged_hdr = primary_hdr
            for k, v in img_hdu.header.items():
                if k not in COMPRESSION_KEYS:
                    merged_hdr[k] = v

            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                fits.PrimaryHDU(data=img_hdu.data, header=merged_hdr).writeto(
                    out_fit_path, overwrite=True, output_verify="silentfix+ignore"
                )
    finally:
        ctx.__exit__(None, None, None)

    return out_fit_path


def strip_fits_extensions(path: str) -> str:
    """Strips double and single FITS extensions (.fit.fz, .fits.fz, .fit, .fits)."""
    lower = path.lower()
    for ext in (".fit.fz", ".fits.fz", ".fit", ".fits"):
        if lower.endswith(ext):
            return path[: -len(ext)]
    return os.path.splitext(path)[0]


def build_solved_output_path(
    image_path: str | None, fallback_base_no_ext: str, save_fz: bool
) -> str:
    """Builds output path '<source_name>_solved.fit' (or '.fit.fz') next to the source file."""
    ext = ".fit.fz" if save_fz else ".fit"
    if image_path and os.path.exists(image_path):
        parent_dir = os.path.dirname(os.path.abspath(image_path))
        base_name = os.path.basename(strip_fits_extensions(image_path))
        if os.path.isdir(parent_dir) and os.access(parent_dir, os.W_OK):
            return os.path.join(parent_dir, f"{base_name}_solved{ext}")
    return f"{fallback_base_no_ext}_solved{ext}"


def write_solved_fits(
    out_path: str, data, hdr: "fits.Header", save_fz: bool
) -> None:
    """Writes the solved FITS file (standard .fit or compressed .fit.fz via CompImageHDU)."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if save_fz and data.ndim == 2:
            comp_hdu = fits.CompImageHDU(data=data, header=hdr)
            fits.HDUList([fits.PrimaryHDU(), comp_hdu]).writeto(
                out_path, overwrite=True, output_verify="silentfix+ignore"
            )
        else:
            fits.PrimaryHDU(data=data, header=hdr).writeto(
                out_path, overwrite=True, output_verify="silentfix+ignore"
            )


class AstapSolverApp:
    def __init__(self, root: tk.Tk, siril: s.SirilInterface):
        self.root = root
        self.siril = siril
        self.cfg = load_config()

        self.root.title("Siril -> ASTAP Plate Solver")
        self.root.resizable(False, False)

        self.image_path: str | None = None
        self.width_px: int = 0
        self.height_px: int = 0

        self.var_astap_path = tk.StringVar(value=self.cfg.get("astap_path", ""))
        self.var_focal_mm = tk.StringVar(value="")
        self.var_mode = tk.StringVar(value="pixel_um")  # "pixel_um" | "sensor_mm"
        self.var_pixel_um = tk.StringVar(value="")
        self.var_sensor_mm = tk.StringVar(value="")
        self.var_fov_deg = tk.StringVar(value="0.0000")
        self.var_ra = tk.StringVar(value="")
        self.var_dec = tk.StringVar(value="")
        self.var_ra_unit = tk.StringVar(value=str(self.cfg.get("ra_unit", "hours")))
        self.var_database = tk.StringVar(value=str(self.cfg.get("database", "auto")))
        self.var_search_radius = tk.StringVar(value=str(self.cfg.get("search_radius", "180")))
        self.var_downsample = tk.StringVar(value=str(self.cfg.get("downsample", "0")))
        self.var_timeout_sec = tk.StringVar(value=str(self.cfg.get("timeout_sec", "360")))
        self.var_save_fz = tk.BooleanVar(value=bool(self.cfg.get("save_fz", False)))
        self.var_cleanup_temp = tk.BooleanVar(value=bool(self.cfg.get("cleanup_temp", True)))
        self.var_status = tk.StringVar(value="Ready.")

        self._build_ui()
        self._load_metadata_from_siril()
        self._recalc_fov()

        for v in (
            self.var_focal_mm,
            self.var_pixel_um,
            self.var_sensor_mm,
            self.var_mode,
        ):
            v.trace_add("write", lambda *_: self._recalc_fov())

    def _build_ui(self) -> None:
        pad = {"padx": 10, "pady": 4}
        frm = ttk.Frame(self.root, padding=10)
        frm.grid(row=0, column=0, sticky="nsew")

        ttk.Label(frm, text="ASTAP executable:").grid(row=0, column=0, sticky="w", **pad)
        ttk.Entry(frm, textvariable=self.var_astap_path, width=38).grid(row=0, column=1, **pad)
        ttk.Button(frm, text="Browse...", command=self._browse_astap).grid(row=0, column=2, **pad)

        self.lbl_frame_info = ttk.Label(
            frm, text="Frame: not detected", foreground="#444444"
        )
        self.lbl_frame_info.grid(row=1, column=0, columnspan=3, sticky="w", **pad)

        ttk.Label(frm, text="Focal length (mm):").grid(row=2, column=0, sticky="w", **pad)
        ttk.Entry(frm, textvariable=self.var_focal_mm, width=18).grid(
            row=2, column=1, columnspan=2, sticky="w", **pad
        )

        rb_frame = ttk.Frame(frm)
        rb_frame.grid(row=3, column=0, columnspan=3, sticky="w", **pad)
        ttk.Radiobutton(
            rb_frame,
            text="Pixel size (µm)",
            variable=self.var_mode,
            value="pixel_um",
        ).pack(side="left", padx=(0, 12))
        ttk.Radiobutton(
            rb_frame,
            text="Sensor width (mm)",
            variable=self.var_mode,
            value="sensor_mm",
        ).pack(side="left")

        ttk.Label(frm, text="Pixel size (µm):").grid(row=4, column=0, sticky="w", **pad)
        self.ent_pixel = ttk.Entry(frm, textvariable=self.var_pixel_um, width=18)
        self.ent_pixel.grid(row=4, column=1, columnspan=2, sticky="w", **pad)

        ttk.Label(frm, text="Sensor width (mm):").grid(row=5, column=0, sticky="w", **pad)
        self.ent_sensor = ttk.Entry(frm, textvariable=self.var_sensor_mm, width=18)
        self.ent_sensor.grid(row=5, column=1, columnspan=2, sticky="w", **pad)

        ttk.Label(frm, text="FOV height (deg, 0=auto):").grid(row=6, column=0, sticky="w", **pad)
        ttk.Entry(
            frm, textvariable=self.var_fov_deg, width=18, state="readonly"
        ).grid(row=6, column=1, columnspan=2, sticky="w", **pad)

        ttk.Label(frm, text="RA (optional):").grid(row=7, column=0, sticky="w", **pad)
        ra_row = ttk.Frame(frm)
        ra_row.grid(row=7, column=1, columnspan=2, sticky="w", **pad)
        ttk.Entry(ra_row, textvariable=self.var_ra, width=18).pack(side="left", padx=(0, 8))
        ttk.Radiobutton(
            ra_row, text="hours", variable=self.var_ra_unit, value="hours"
        ).pack(side="left", padx=(0, 6))
        ttk.Radiobutton(
            ra_row, text="deg", variable=self.var_ra_unit, value="deg"
        ).pack(side="left")

        ttk.Label(frm, text="Dec (deg, optional):").grid(row=8, column=0, sticky="w", **pad)
        ttk.Entry(frm, textvariable=self.var_dec, width=18).grid(
            row=8, column=1, columnspan=2, sticky="w", **pad
        )

        ttk.Label(frm, text="Star database (-D):").grid(
            row=9, column=0, sticky="w", **pad
        )
        ttk.Entry(frm, textvariable=self.var_database, width=18).grid(
            row=9, column=1, columnspan=2, sticky="w", **pad
        )

        ttk.Label(frm, text="Search radius (deg, 180=all-sky):").grid(
            row=10, column=0, sticky="w", **pad
        )
        ttk.Entry(frm, textvariable=self.var_search_radius, width=18).grid(
            row=10, column=1, columnspan=2, sticky="w", **pad
        )

        ttk.Label(frm, text="Downsample (0=auto, 1, 2, 4):").grid(
            row=11, column=0, sticky="w", **pad
        )
        ttk.Entry(frm, textvariable=self.var_downsample, width=18).grid(
            row=11, column=1, columnspan=2, sticky="w", **pad
        )

        ttk.Label(frm, text="ASTAP timeout (sec):").grid(
            row=12, column=0, sticky="w", **pad
        )
        ttk.Entry(frm, textvariable=self.var_timeout_sec, width=18).grid(
            row=12, column=1, columnspan=2, sticky="w", **pad
        )

        ttk.Checkbutton(
            frm,
            text="Save result as compressed .fit.fz (for 2D frames)",
            variable=self.var_save_fz,
        ).grid(row=13, column=0, columnspan=3, sticky="w", **pad)

        ttk.Checkbutton(
            frm,
            text="Remove temporary files after loading",
            variable=self.var_cleanup_temp,
        ).grid(row=14, column=0, columnspan=3, sticky="w", **pad)

        btn_frame = ttk.Frame(frm)
        btn_frame.grid(row=15, column=0, columnspan=3, pady=(10, 5))
        ttk.Button(
            btn_frame, text="Solve with ASTAP & Load", command=self._run_solve
        ).pack(side="left", padx=5)
        ttk.Button(btn_frame, text="Close", command=self.root.destroy).pack(
            side="left", padx=5
        )

        ttk.Label(
            frm, textvariable=self.var_status, wraplength=440, foreground="#1b4d3e"
        ).grid(row=16, column=0, columnspan=3, sticky="w", **pad)

    def _browse_astap(self) -> None:
        path = filedialog.askopenfilename(title="Select ASTAP executable")
        if path:
            self.var_astap_path.set(path)

    @staticmethod
    def _parse_fits_line(line: str) -> tuple[str, object] | None:
        """Parses a single FITS header line like 'KEY = VALUE / comment'."""
        if "=" not in line:
            return None
        left, right = line.split("=", 1)
        key = left.strip().upper()
        if not key or key in ("COMMENT", "HISTORY", "END"):
            return None

        val_part = right.strip()
        if val_part.startswith("'"):
            m = re.match(r"^'((?:''|[^'])*)'", val_part)
            if m:
                return key, m.group(1).replace("''", "'").strip()
        if "/" in val_part:
            val_part = val_part.split("/", 1)[0].strip()
        if val_part == "T":
            return key, True
        if val_part == "F":
            return key, False
        try:
            if "." in val_part or "E" in val_part.upper():
                return key, float(val_part)
            return key, int(val_part)
        except ValueError:
            return key, val_part

    @classmethod
    def _extract_header_dict(cls, raw_header) -> dict:
        result = {}
        if not raw_header:
            return result

        if isinstance(raw_header, str):
            for line in raw_header.splitlines():
                parsed = cls._parse_fits_line(line)
                if parsed:
                    result[parsed[0]] = parsed[1]
            return result

        if isinstance(raw_header, dict):
            for k, v in raw_header.items():
                if k:
                    result[str(k).strip().upper()] = v
            return result

        for item in raw_header:
            try:
                if isinstance(item, str):
                    parsed = cls._parse_fits_line(item)
                    if parsed:
                        result[parsed[0]] = parsed[1]
                    continue
                if isinstance(item, dict):
                    key = item.get("keyword") or item.get("key") or item.get("name")
                    val = item.get("value")
                elif hasattr(item, "keyword") and hasattr(item, "value"):
                    key = item.keyword
                    val = item.value
                elif isinstance(item, (list, tuple)) and len(item) >= 2:
                    key, val = item[0], item[1]
                else:
                    continue

                if key:
                    result[str(key).strip().upper()] = val
            except Exception:
                continue
        return result

    @staticmethod
    def _parse_float_safe(val) -> float | None:
        if val is None or isinstance(val, bool):
            return None
        if isinstance(val, (int, float)):
            f = float(val)
            return f if math.isfinite(f) else None
        s_val = str(val).strip().replace(",", ".")
        if not s_val:
            return None
        m = re.search(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", s_val)
        if not m:
            return None
        try:
            f = float(m.group(0))
            return f if math.isfinite(f) else None
        except ValueError:
            return None

    def _load_metadata_from_siril(self) -> None:
        """Reads frame dimensions, optics, and coordinates from the active Siril image."""
        try:
            if hasattr(self.siril, "is_image_loaded") and not self.siril.is_image_loaded():
                self.var_status.set("No image loaded in Siril. Enter parameters manually.")
                return

            if hasattr(self.siril, "get_image_filename"):
                try:
                    fname = self.siril.get_image_filename()
                    if fname:
                        self.image_path = str(fname)
                except Exception:
                    pass

            if hasattr(self.siril, "get_image_shape"):
                try:
                    shape = self.siril.get_image_shape()
                    if isinstance(shape, (list, tuple)) and len(shape) >= 2:
                        self.height_px = int(shape[-2])
                        self.width_px = int(shape[-1])
                except Exception:
                    pass

            header_dict = {}

            if hasattr(self.siril, "get_image_fits_header"):
                try:
                    hdr = self.siril.get_image_fits_header()
                    header_dict.update(self._extract_header_dict(hdr))
                except Exception:
                    pass

            if self.image_path and os.path.exists(self.image_path) and fits is not None:
                try:
                    ctx, hdul = open_fits_quiet(self.image_path)
                    try:
                        with hdul:
                            hdr = next(
                                (h.header for h in hdul if getattr(h, "data", None) is not None),
                                hdul[0].header,
                            )
                            file_hdr = self._extract_header_dict(hdr)
                            for k, v in file_hdr.items():
                                header_dict.setdefault(k, v)
                    finally:
                        ctx.__exit__(None, None, None)
                except Exception:
                    pass

            if not header_dict and fits is not None:
                meta_tmp_dir = tempfile.mkdtemp(
                    prefix="siril_meta_", dir="/tmp" if os.path.isdir("/tmp") else None
                )
                meta_base = os.path.join(meta_tmp_dir, "meta_frame")
                try:
                    self.siril.cmd(f'save "{meta_base.replace(os.sep, "/")}"')
                    for ext in (".fit", ".fits", ".fit.fz", ".fits.fz"):
                        cand = meta_base + ext
                        if os.path.exists(cand) and os.path.getsize(cand) > 0:
                            ctx, hdul = open_fits_quiet(cand)
                            try:
                                with hdul:
                                    hdr = next(
                                        (
                                            h.header
                                            for h in hdul
                                            if getattr(h, "data", None) is not None
                                        ),
                                        hdul[0].header,
                                    )
                                    header_dict.update(self._extract_header_dict(hdr))
                            finally:
                                ctx.__exit__(None, None, None)
                            break
                finally:
                    shutil.rmtree(meta_tmp_dir, ignore_errors=True)

            if self.width_px <= 0:
                w_from_hdr = self._parse_float_safe(
                    header_dict.get("NAXIS1") or header_dict.get("ZNAXIS1")
                )
                if w_from_hdr and w_from_hdr > 0:
                    self.width_px = int(w_from_hdr)

            if self.height_px <= 0:
                h_from_hdr = self._parse_float_safe(
                    header_dict.get("NAXIS2") or header_dict.get("ZNAXIS2")
                )
                if h_from_hdr and h_from_hdr > 0:
                    self.height_px = int(h_from_hdr)

            if self.width_px > 0 and self.height_px > 0:
                short_name = (
                    os.path.basename(self.image_path) if self.image_path else "Siril buffer"
                )
                self.lbl_frame_info.config(
                    text=f"Frame: {short_name} ({self.width_px} x {self.height_px} px)"
                )

            px_um = None
            for p_key in ("XPIXSZ", "PIXSIZE1", "PIXSIZE2"):
                px_um = self._parse_float_safe(header_dict.get(p_key))
                if px_um and px_um > 0:
                    break

            if px_um and px_um > 0:
                self.var_mode.set("pixel_um")
                self.var_pixel_um.set(f"{px_um:.2f}")
                if self.width_px > 0:
                    sensor_w = (px_um * self.width_px) / 1000.0
                    self.var_sensor_mm.set(f"{sensor_w:.3f}")

            focal_val = None
            for f_key in ("FOCALLEN", "FOCAL"):
                focal_val = self._parse_float_safe(header_dict.get(f_key))
                if focal_val and focal_val > 0:
                    break

            if (not focal_val or focal_val <= 0) and px_um and px_um > 0:
                cdelt = self._parse_float_safe(
                    header_dict.get("CDELT2") or header_dict.get("CDELT1")
                )
                if cdelt and abs(cdelt) > 0:
                    arcsec_per_px = abs(cdelt) * 3600.0
                    focal_val = (206.264806247 * px_um) / arcsec_per_px

            if focal_val and focal_val > 0:
                self.var_focal_mm.set(f"{focal_val:.1f}")

            if "RA" in header_dict and header_dict["RA"] is not None:
                ra_num = self._parse_float_safe(header_dict["RA"])
                if ra_num is not None:
                    self.var_ra_unit.set("deg")
                    self.var_ra.set(f"{ra_num:.6f}")
                elif str(header_dict["RA"]).strip():
                    self.var_ra_unit.set("hours")
                    self.var_ra.set(str(header_dict["RA"]).strip())
            elif "OBJCTRA" in header_dict and str(header_dict["OBJCTRA"]).strip():
                self.var_ra_unit.set("hours")
                self.var_ra.set(str(header_dict["OBJCTRA"]).strip())

            for dec_key in ("DEC", "OBJCTDEC"):
                raw_dec = header_dict.get(dec_key)
                if raw_dec is not None and str(raw_dec).strip():
                    dec_num = self._parse_float_safe(raw_dec)
                    if dec_num is not None and isinstance(raw_dec, (int, float)):
                        self.var_dec.set(f"{dec_num:.6f}")
                    else:
                        self.var_dec.set(str(raw_dec).strip())
                    break

            self._recalc_fov()
            self.var_status.set(
                f"Metadata loaded from header ({len(header_dict)} keys)."
            )
        except Exception as exc:
            self.var_status.set(f"Failed to read headers: {exc}")

    def _recalc_fov(self) -> None:
        is_px = self.var_mode.get() == "pixel_um"
        self.ent_pixel.config(state="normal" if is_px else "disabled")
        self.ent_sensor.config(state="disabled" if is_px else "normal")

        try:
            focal = float(self.var_focal_mm.get().replace(",", "."))
        except ValueError:
            self.var_fov_deg.set("0.0000")
            return

        if self.width_px <= 0 or self.height_px <= 0:
            self.var_fov_deg.set("0.0000")
            return

        fov = 0.0
        if is_px:
            try:
                px_um = float(self.var_pixel_um.get().replace(",", "."))
                fov = compute_fov_height_deg(
                    focal, self.width_px, self.height_px, pixel_um=px_um
                )
            except ValueError:
                fov = 0.0
        else:
            try:
                s_mm = float(self.var_sensor_mm.get().replace(",", "."))
                fov = compute_fov_height_deg(
                    focal, self.width_px, self.height_px, sensor_width_mm=s_mm
                )
            except ValueError:
                fov = 0.0

        self.var_fov_deg.set(f"{fov:.4f}")

    def _run_solve(self) -> None:
        astap_exe = self.var_astap_path.get().strip()
        if not astap_exe or not os.path.exists(astap_exe):
            messagebox.showerror("Error", "Please specify a valid path to the ASTAP executable.")
            return

        try:
            fov = float(self.var_fov_deg.get())
        except ValueError:
            fov = 0.0

        try:
            timeout_sec = max(10, int(float(self.var_timeout_sec.get().strip() or "360")))
        except ValueError:
            timeout_sec = 360

        database_val = self.var_database.get().strip() or "auto"
        search_radius_val = self.var_search_radius.get().strip() or "180"
        downsample_val = self.var_downsample.get().strip() or "0"
        ra_unit_val = self.var_ra_unit.get() or "hours"
        save_fz_val = bool(self.var_save_fz.get())

        self.cfg["astap_path"] = astap_exe
        self.cfg["database"] = database_val
        self.cfg["search_radius"] = search_radius_val
        self.cfg["downsample"] = downsample_val
        self.cfg["timeout_sec"] = str(timeout_sec)
        self.cfg["ra_unit"] = ra_unit_val
        self.cfg["save_fz"] = save_fz_val
        self.cfg["cleanup_temp"] = bool(self.var_cleanup_temp.get())
        save_config(self.cfg)

        base_tmp = "/tmp" if os.path.isdir("/tmp") else tempfile.gettempdir()
        tmp_dir = tempfile.mkdtemp(prefix="siril_astap_", dir=base_tmp)
        base_no_ext = os.path.join(tmp_dir, "to_solve")
        siril_target = base_no_ext.replace("\\", "/")

        try:
            self.var_status.set("Saving current frame from Siril...")
            self.root.update_idletasks()

            self.siril.cmd(f'save "{siril_target}"')

            created_file = None
            for candidate in (
                base_no_ext + ".fit",
                base_no_ext + ".fits",
                base_no_ext + ".fit.fz",
                base_no_ext + ".fits.fz",
            ):
                if os.path.exists(candidate) and os.path.getsize(candidate) > 0:
                    created_file = candidate
                    break

            if not created_file:
                raise RuntimeError(
                    "Siril did not create a temporary file. Check if an image is open and inspect the Siril console."
                )

            if created_file.endswith(".fz"):
                self.var_status.set("Unpacking .fit.fz to .fit for ASTAP...")
                self.root.update_idletasks()
                fits_for_astap = unpack_fz_to_fit(
                    created_file, base_no_ext + "_unpacked.fit"
                )
            else:
                fits_for_astap = created_file

            base_data = None
            base_hdr = fits.Header() if fits is not None else None
            if fits is not None and os.path.exists(fits_for_astap):
                ctx, hdul_orig = open_fits_quiet(fits_for_astap)
                try:
                    with hdul_orig:
                        orig_hdu = next(
                            (
                                h
                                for h in hdul_orig
                                if getattr(h, "data", None) is not None and h.data.size > 0
                            ),
                            None,
                        )
                        if orig_hdu is None:
                            raise RuntimeError("Source FITS file contains no image data.")
                        base_data = orig_hdu.data.copy()
                        for k, v in orig_hdu.header.items():
                            if (
                                not k
                                or k in COMPRESSION_KEYS
                                or k.startswith(("TTYPE", "TFORM", "TUNIT", "COMMENT", "HISTORY"))
                                or k
                                in (
                                    "SIMPLE",
                                    "BITPIX",
                                    "NAXIS",
                                    "NAXIS1",
                                    "NAXIS2",
                                    "NAXIS3",
                                    "EXTEND",
                                )
                            ):
                                continue
                            try:
                                base_hdr[k] = v
                            except Exception:
                                pass
                finally:
                    ctx.__exit__(None, None, None)

            fov_arg = f"{fov:.4f}" if fov > 0 else "0"
            coord_args = build_astap_coord_args(
                self.var_ra.get(), self.var_dec.get(), ra_unit_val
            )

            cmd = [
                astap_exe,
                "-f",
                fits_for_astap,
                "-fov",
                fov_arg,
                "-D",
                database_val,
                "-r",
                search_radius_val,
                "-z",
                downsample_val,
                *coord_args,
                "-update",
            ]

            coord_info = " (with RA/Dec)" if coord_args else ""
            self.var_status.set(
                f"ASTAP: FOV={fov_arg}°, db={database_val}, radius={search_radius_val}°{coord_info}..."
            )
            self.root.update_idletasks()

            env = os.environ.copy()
            env["GTK_MODULES"] = ""

            proc = subprocess.run(
                cmd, capture_output=True, text=True, timeout=timeout_sec, env=env
            )

            ini_path = os.path.splitext(fits_for_astap)[0] + ".ini"
            wcs_sidecar = os.path.splitext(fits_for_astap)[0] + ".wcs"
            solved_fits_path = build_solved_output_path(
                self.image_path, base_no_ext, save_fz_val
            )

            wcs_found = {}
            if fits is not None and os.path.exists(wcs_sidecar):
                try:
                    ctx_w, hdul_wcs = open_fits_quiet(wcs_sidecar)
                    try:
                        with hdul_wcs:
                            w_hdr = hdul_wcs[0].header
                            for k in WCS_KEYS:
                                if k in w_hdr:
                                    wcs_found[k] = w_hdr[k]
                    finally:
                        ctx_w.__exit__(None, None, None)
                except Exception:
                    pass

            if not wcs_found and fits is not None and os.path.exists(fits_for_astap):
                try:
                    ctx_u, hdul_upd = open_fits_quiet(fits_for_astap)
                    try:
                        with hdul_upd:
                            upd_hdr = hdul_upd[0].header
                            for k in WCS_KEYS:
                                if k in upd_hdr:
                                    wcs_found[k] = upd_hdr[k]
                    finally:
                        ctx_u.__exit__(None, None, None)
                except Exception:
                    pass

            solved_ok = ("CRVAL1" in wcs_found and "CRVAL2" in wcs_found) or (
                "CTYPE1" in wcs_found and "RA---TAN" in str(wcs_found.get("CTYPE1", ""))
            )
            if not solved_ok and fits is None:
                solved_ok = proc.returncode == 0

            if not solved_ok:
                ini_tail = ""
                if os.path.exists(ini_path):
                    try:
                        with open(ini_path, "r", encoding="utf-8", errors="replace") as f:
                            ini_tail = f.read().strip()[-500:]
                    except Exception:
                        pass
                raw_tail = (ini_tail or proc.stderr or proc.stdout or "").strip()[-500:]
                messagebox.showwarning(
                    "ASTAP solver did not find a match",
                    f"Plate solve failed (exit code {proc.returncode}).\n"
                    f"Check FOV ({fov_arg}°), database ({database_val}), search radius ({search_radius_val}°), and frame linearity.\n\n{raw_tail}",
                )
                self.var_status.set("No solution found.")
                return

            if fits is not None and base_data is not None:
                for k, v in wcs_found.items():
                    try:
                        base_hdr[k] = v
                    except Exception:
                        pass
                write_solved_fits(solved_fits_path, base_data, base_hdr, save_fz_val)
            else:
                shutil.copy2(fits_for_astap, solved_fits_path)

            self.var_status.set(
                f"Loading {os.path.basename(solved_fits_path)} into Siril..."
            )
            self.root.update_idletasks()

            siril_load_path = solved_fits_path.replace("\\", "/")
            self.siril.cmd(f'load "{siril_load_path}"')

            if self.var_cleanup_temp.get():
                shutil.rmtree(tmp_dir, ignore_errors=True)

            self.var_status.set(
                f"Done! Saved: {os.path.basename(solved_fits_path)}"
            )

        except Exception as exc:
            messagebox.showerror("Execution error", str(exc))
            self.var_status.set(f"Error: {exc}")


def main():
    siril = s.SirilInterface()
    try:
        siril.connect()
    except Exception as exc:
        print(f"Failed to connect to Siril: {exc}")
        return

    root = tk.Tk()
    AstapSolverApp(root, siril)
    root.mainloop()


if __name__ == "__main__":
    main()
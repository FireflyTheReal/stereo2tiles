#!/usr/bin/env python3
"""
stereo2tiles.py: Maxar/WorldView stereo pair -> 2 m DEM -> web terrain tiles.

Pipeline (each step is checked, logged and resumable):
  0  prepare    crop the base DEM to the area of interest, convert it to WGS84
                ellipsoid heights (dem_geoid), fill holes and smooth it
  1  align      bundle_adjust on the raw images and their XML cameras
  2  mapproject both images onto the smoothed base DEM, same grid and box
  3  stereo     parallel_stereo (asp_mgm, subpixel mode 9) -> point cloud
  4  dem        point2dem at 2 m, plus the triangulation error image
  5  coreg      Nuth & Kaab co-registration to the base DEM (pc_align),
                applied to the point cloud and re-gridded; kept only if it
                makes the fit to the base DEM better
  6  cleanup    delete the point clouds and correlation files at once
  7  finalize   mask bad triangulation, fill small holes, blend with the base
                DEM, write COGs (ellipsoid and EGM2008 heights) and a source mask
  8  ortho      orthoimage of the left image on the final DEM (optional)
  9  tiles      Cesium quantized-mesh (with vertex normals) and/or Terrarium
                PNG/WebP tiles (Three.js, MapLibre, GlobeCraft)
 10  report     quality_report.json

Run on Linux or WSL2 with the NASA Ames Stereo Pipeline (ASP, 3.4 or newer) and
GDAL on $PATH. Python packages: numpy, rasterio, pillow, and for quantized-mesh
tiles also pydelatin and quantized-mesh-encoder:

    pip install numpy rasterio pillow pydelatin quantized-mesh-encoder

Quick start: edit the CONFIG block below, or pass the same keys on the command
line (python3 stereo2tiles.py --help), then:

    python3 stereo2tiles.py --resume

After a failure, fix the cause and run the same command with --resume: finished
steps are skipped. --from-step STEP re-runs from a step; --dry-run prints the
commands. All tool output is in <output_dir>/logs/.

Outputs in <output_dir>/final/ (COGs, UTM):
  dem_2m_ellipsoid.tif               fused DEM, WGS84 ellipsoid heights
  dem_2m_egm2008.tif                 same, EGM2008 heights (sea level)
  dem_2m_stereo_only_ellipsoid.tif   stereo heights only, voids kept
  source_mask.tif                    1 stereo, 2 interpolated hole, 3 base DEM
  ortho_left_<gsd>m.tif              orthoimage on the new DEM
and <output_dir>/tiles/, <output_dir>/quality_report.json.

Viewing the tiles: serve <output_dir>/tiles over HTTP (python3 -m http.server).
  Cesium:   viewer.terrainProvider = await Cesium.CesiumTerrainProvider.fromUrl(
                "http://localhost:8000/quantized-mesh/", {requestVertexNormals: true});
  Three.js / MapLibre: terrarium/{z}/{x}/{y}.webp, encoding "terrarium";
            transparent pixels have no data.

Note: the result is a surface model (DSM: roofs, tree tops), like the imagery.
Maxar licences usually forbid publishing derived elevation data.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import json
import logging
import math
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

# ---------------------------------------------------------------------------
# CONFIGURATION: edit here, or override any key on the command line
# (for example --left-img /data/L.TIF --aoi-lonlat 7.62 45.90 7.70 45.96).
# ---------------------------------------------------------------------------
CONFIG = {
    # Inputs: a single-strip panchromatic pair (P1BS). Multi-part strips
    # (_R1C1, _R2C1, ...) must be joined with ASP's dg_mosaic first.
    "left_img": "data/left_P1BS.TIF",
    "right_img": "data/right_P1BS.TIF",
    "left_xml": "data/left_P1BS.XML",
    "right_xml": "data/right_P1BS.XML",
    # Coarse base DEM, e.g. Copernicus GLO-30. It is used for mapprojection,
    # co-registration and to fill voids. Set its vertical datum correctly:
    # Copernicus = "egm2008", SRTM/NASADEM = "egm96", already ellipsoidal = "ellipsoid".
    "base_dem": "data/copernicus_glo30.tif",
    "base_dem_vertical": "egm2008",
    "output_dir": "out",
    "max_threads": os.cpu_count() or 4,

    # Area of interest in degrees: [min_lon, min_lat, max_lon, max_lat].
    # Keep it small (a few km per side). None = use the base DEM's extent.
    "aoi_lonlat": None,

    # Camera model. "dg" = exact WorldView linescan model from the XML (best);
    # "rpc" = the RPC model from the same XML (slightly less accurate).
    "session": "dg",
    # Run wv_correct first. Only for WorldView-1/2 images processed before
    # 26 May 2022; it makes newer WV-2 images and WV-3 panchromatic images worse.
    "wv_correct": False,

    # Resolution: mapprojection ground sample distance (m) and DEM spacing (m).
    # The DEM spacing should be about 3-4x the mapprojection GSD.
    "map_gsd": 0.5,
    "dem_spacing": 2.0,

    # Stereo: asp_mgm with subpixel mode 9 is ASP's recommended quality setting
    # for mapprojected images. Options: asp_mgm, asp_final_mgm, asp_sgm, asp_bm.
    "stereo_algorithm": "asp_mgm",
    "subpixel_mode": 9,

    # Co-registration to the base DEM (Nuth & Kaab, translation only).
    # coreg_mode: "vertical" applies only the height shift, "full" also the
    # horizontal one, "auto" = vertical when the base DEM is much coarser than
    # the output (a 30 m DEM cannot fix a 2 m DEM's horizontal position; the
    # Buenos Aires lidar test confirmed this).
    "coregister": True,
    "coreg_mode": "auto",
    "coreg_max_displacement_m": 40.0,

    # Triangulation error filter: threshold = median + k * NMAD, clamped.
    "tri_error_k": 5.0,
    "tri_error_min_m": 0.75,
    "tri_error_max_m": 4.0,

    # Void filling: holes up to this many DEM pixels are interpolated; larger
    # holes take the base DEM, blended over this many pixels.
    "hole_fill_px": 50,
    "blend_px": 25,

    # Outputs
    "make_ortho": True,
    "tiles": ["quantized-mesh", "terrarium"],
    "terrarium_format": "webp",       # "webp" (lossless) or "png"
    "terrarium_tile_size": 512,       # 512 matches Mapterhorn; 256 is classic
    "terrarium_min_zoom": None,       # None = max zoom - 6
    "qmesh_final_max_error_m": 1.0,   # mesh tolerance at the deepest level (m)
    "base_context_deg": 0.15,         # base DEM margin around the AOI for low zoom tiles
    "cog_compression": "DEFLATE",     # DEFLATE or LZW (with float predictor) or ZSTD

    # Resource limits
    "disk_budget_gb": 40.0,           # refuse to start if the estimate is larger
    "min_free_gb": 5.0,               # stop if the disk falls below this
    "keep_intermediates": False,

    # Extra arguments passed to the ASP tools, as lists of strings.
    "extra_bundle_adjust_args": [],
    "extra_mapproject_args": [],
    "extra_stereo_args": [],
    "extra_point2dem_args": [],
}

STEPS = ["prepare", "align", "mapproject", "stereo", "dem", "coreg", "cleanup",
         "finalize", "ortho", "tiles", "report"]
NODATA = -9999.0
ASP_TOOLS = ["bundle_adjust", "mapproject", "parallel_stereo", "point2dem", "pc_align",
             "dem_geoid", "dem_mosaic"]
GDAL_TOOLS = ["gdalwarp", "gdal_translate", "gdalinfo"]
WGS84_A = 6378137.0

log = logging.getLogger("stereo2tiles")


class PipelineError(RuntimeError):
    """A step failed; the message says which and where its log is."""


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def setup_logging(out: Path) -> None:
    (out / "logs").mkdir(parents=True, exist_ok=True)
    fmt = logging.Formatter("%(asctime)s %(levelname)-7s %(message)s", "%H:%M:%S")
    log.setLevel(logging.INFO)
    log.handlers.clear()
    console = logging.StreamHandler(sys.stdout)
    console.setFormatter(fmt)
    log.addHandler(console)
    fileh = logging.FileHandler(out / "logs" / "pipeline.log")
    fileh.setFormatter(fmt)
    log.addHandler(fileh)


def human_gb(nbytes: float) -> str:
    return f"{nbytes / 1024 ** 3:.1f} GB"


def dir_size(path: Path) -> int:
    total = 0
    if path.exists():
        for p in path.rglob("*"):
            try:
                if p.is_file() and not p.is_symlink():
                    total += p.stat().st_size
            except OSError:
                pass
    return total


def ram_gb() -> float:
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 1024 ** 3
    except (ValueError, OSError, AttributeError):
        return 8.0


def robust_stats(values):
    """Median and NMAD (1.4826 * median absolute deviation) of a 1-D array."""
    import numpy as np
    v = values[np.isfinite(values)]
    if v.size == 0:
        return float("nan"), float("nan"), 0
    med = float(np.median(v))
    nmad = float(1.4826 * np.median(np.abs(v - med)))
    return med, nmad, int(v.size)


class Runner:
    """Runs external tools with logging, error checks and disk guards."""

    def __init__(self, cfg: dict, out: Path, dry_run: bool):
        self.cfg = cfg
        self.out = out
        self.dry_run = dry_run
        self.counter = 0
        self.peak_work_bytes = 0
        self._proc = None
        self.last_log = None

    def check_disk(self) -> None:
        if self.dry_run:
            return
        free = shutil.disk_usage(self.out).free
        used = dir_size(self.out)
        self.peak_work_bytes = max(self.peak_work_bytes, used)
        if free < self.cfg["min_free_gb"] * 1024 ** 3:
            raise PipelineError(
                f"Only {human_gb(free)} free on the output disk (minimum "
                f"{self.cfg['min_free_gb']} GB). Free space or shrink the AOI.")
        if used > self.cfg["disk_budget_gb"] * 1024 ** 3:
            raise PipelineError(
                f"The work folder uses {human_gb(used)}, over the budget of "
                f"{self.cfg['disk_budget_gb']} GB. Shrink the AOI or raise map_gsd.")

    def run(self, cmd, name: str, cwd: Path | None = None, env: dict | None = None) -> None:
        """Run one tool. Stops the pipeline with the log tail if it fails."""
        cmd = [str(c) for c in cmd]
        self.counter += 1
        logfile = self.out / "logs" / f"{self.counter:02d}_{name}.log"
        self.last_log = logfile
        printable = " ".join(_quote(c) for c in cmd)
        log.info("$ %s", printable)
        if self.dry_run:
            return
        self.check_disk()
        t0 = time.time()
        with open(logfile, "w") as fh:
            fh.write(f"# {printable}\n# started {_dt.datetime.now().isoformat()}\n")
            fh.flush()
            full_env = dict(os.environ, **(env or {}))
            self._proc = subprocess.Popen(cmd, stdout=fh, stderr=subprocess.STDOUT,
                                          cwd=cwd, env=full_env, start_new_session=True)
            last_beat = t0
            while True:
                try:
                    rc = self._proc.wait(timeout=30)
                    break
                except subprocess.TimeoutExpired:
                    now = time.time()
                    if now - last_beat >= 300:
                        log.info("  ... %s running for %d min", name, (now - t0) // 60)
                        last_beat = now
                    self.check_disk_during(name)
            self._proc = None
        dt = time.time() - t0
        if rc != 0:
            tail = _tail(logfile, 40)
            raise PipelineError(
                f"{name} failed with exit code {rc} after {dt / 60:.1f} min.\n"
                f"Log: {logfile}\n--- last lines ---\n{tail}")
        log.info("  %s done in %.1f min", name, dt / 60)

    def check_disk_during(self, name: str) -> None:
        try:
            self.check_disk()
        except PipelineError:
            self.kill()
            raise PipelineError(f"{name} was stopped: disk limit reached. "
                                f"See {self.out / 'logs'}") from None

    def kill(self) -> None:
        if self._proc and self._proc.poll() is None:
            try:
                os.killpg(self._proc.pid, signal.SIGTERM)
                self._proc.wait(timeout=20)
            except (ProcessLookupError, subprocess.TimeoutExpired):
                try:
                    os.killpg(self._proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass

    def capture(self, cmd) -> str:
        """Run a quick command and return its output (no log file)."""
        res = subprocess.run([str(c) for c in cmd], capture_output=True, text=True)
        if res.returncode != 0:
            raise PipelineError(f"{' '.join(map(str, cmd))} failed:\n{res.stderr[-2000:]}")
        return res.stdout


def _quote(s: str) -> str:
    return s if re.fullmatch(r"[\w@%+=:,./-]+", s) else "'" + s.replace("'", "'\\''") + "'"


def _tail(path: Path, n: int) -> str:
    try:
        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            size = fh.tell()
            fh.seek(max(0, size - 20000))
            lines = fh.read().decode(errors="replace").splitlines()
        return "\n".join(lines[-n:])
    except OSError:
        return "(no log)"


def require_file(path: Path, what: str) -> Path:
    if not path.is_file() or path.stat().st_size == 0:
        raise PipelineError(f"Expected {what} was not written: {path}")
    return path


def remove(path: Path) -> int:
    """Delete a file or folder; return the bytes freed."""
    if not path.exists():
        return 0
    size = dir_size(path) if path.is_dir() else path.stat().st_size
    if path.is_dir():
        shutil.rmtree(path)
    else:
        path.unlink()
    return size


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------

def utm_epsg(lon: float, lat: float) -> int:
    if abs(lat) > 84:
        raise PipelineError("AOI is beyond UTM's range (|lat| > 84). Use a polar "
                            "stereographic projection and adapt utm_epsg().")
    zone = int((lon + 180.0) // 6.0) + 1
    return (32600 if lat >= 0 else 32700) + zone


def utm_proj(epsg: int) -> str:
    zone, south = epsg % 100, epsg >= 32700
    return f"+proj=utm +zone={zone}{' +south' if south else ''} +datum=WGS84 +units=m +no_defs"


def snap_box(box, step: float, pad: float = 0.0):
    xmin, ymin, xmax, ymax = box
    return (math.floor((xmin - pad) / step) * step, math.floor((ymin - pad) / step) * step,
            math.ceil((xmax + pad) / step) * step, math.ceil((ymax + pad) / step) * step)


def raster_bounds_lonlat(path: Path):
    import rasterio
    from rasterio.warp import transform_bounds
    with rasterio.open(path) as ds:
        return transform_bounds(ds.crs, "EPSG:4326", *ds.bounds, densify_pts=21)


def read_band(path: Path):
    """Return (array float32 with NaN for nodata, profile)."""
    import numpy as np
    import rasterio
    with rasterio.open(path) as ds:
        arr = ds.read(1, masked=True).astype("float32")
        prof = ds.profile
    return np.ma.filled(arr, np.nan), prof


def write_band(path: Path, arr, prof, nodata=NODATA, dtype="float32") -> None:
    import numpy as np
    import rasterio
    p = dict(prof)
    p.update(driver="GTiff", dtype=dtype, count=1, nodata=nodata, compress="DEFLATE",
             predictor=3 if dtype.startswith("float") else 2, tiled=True,
             blockxsize=512, blockysize=512, BIGTIFF="IF_SAFER")
    data = arr
    if dtype.startswith("float"):
        data = np.where(np.isfinite(arr), arr, nodata).astype(dtype)
    with rasterio.open(path, "w", **p) as ds:
        ds.write(data, 1)


# ---------------------------------------------------------------------------
# The pipeline
# ---------------------------------------------------------------------------

class Pipeline:
    def __init__(self, cfg: dict, dry_run: bool = False):
        self.cfg = cfg
        self.out = Path(cfg["output_dir"]).resolve()
        self.out.mkdir(parents=True, exist_ok=True)
        setup_logging(self.out)
        self.dry_run = dry_run
        self.r = Runner(cfg, self.out, dry_run)
        self.state_dir = self.out / ".state"
        self.state_dir.mkdir(exist_ok=True)
        self.d = {k: self.out / k for k in ("base", "ba", "ba_aligned", "map", "stereo",
                                             "dem", "align", "final", "tiles")}
        for p in self.d.values():
            p.mkdir(exist_ok=True)
        self.meta_path = self.state_dir / "meta.json"
        self.meta = json.loads(self.meta_path.read_text()) if self.meta_path.exists() else {}
        self.threads = max(1, int(cfg["max_threads"]))

    # -- state -----------------------------------------------------------
    def save_meta(self) -> None:
        self.meta_path.write_text(json.dumps(self.meta, indent=2, default=str))

    def done(self, step: str) -> bool:
        return (self.state_dir / f"{step}.done").exists()

    def mark(self, step: str) -> None:
        if not self.dry_run:
            (self.state_dir / f"{step}.done").write_text(_dt.datetime.now().isoformat())

    def reset_from(self, step: str) -> None:
        for s in STEPS[STEPS.index(step):]:
            p = self.state_dir / f"{s}.done"
            if p.exists():
                p.unlink()

    # -- checks ----------------------------------------------------------
    def preflight(self) -> None:
        c = self.cfg
        missing = [t for t in ASP_TOOLS + GDAL_TOOLS if shutil.which(t) is None]
        if c["wv_correct"] and shutil.which("wv_correct") is None:
            missing.append("wv_correct")
        if missing and not self.dry_run:
            raise PipelineError("Not found on $PATH: " + ", ".join(missing) +
                                ". Add ASP's bin folder and GDAL to PATH.")
        for k in ("left_img", "right_img", "left_xml", "right_xml", "base_dem"):
            if not Path(c[k]).is_file() and not self.dry_run:
                raise PipelineError(f"{k} not found: {c[k]}")
        mods = ["numpy", "rasterio"]
        if "terrarium" in c["tiles"]:
            mods.append("PIL")
        if "quantized-mesh" in c["tiles"]:
            mods += ["pydelatin", "quantized_mesh_encoder"]
        bad = []
        for m in mods:
            try:
                __import__(m)
            except ImportError:
                bad.append(m)
        if bad:
            names = {"PIL": "pillow", "quantized_mesh_encoder": "quantized-mesh-encoder"}
            raise PipelineError("Missing Python packages: pip install " +
                                " ".join(names.get(m, m) for m in bad))
        if c["stereo_algorithm"] not in ("asp_mgm", "asp_final_mgm", "asp_sgm", "asp_bm"):
            raise PipelineError(
                "stereo_algorithm must be one of asp_mgm, asp_final_mgm, asp_sgm, asp_bm. "
                "The external 'mgm'/'mgm_multi' need local_epipolar alignment of raw "
                "images and do not take mapprojected input.")
        if c["dem_spacing"] < 2.5 * c["map_gsd"]:
            log.warning("dem_spacing %.2f m is less than 2.5x map_gsd %.2f m: the DEM "
                        "will be noisy without real extra detail.", c["dem_spacing"], c["map_gsd"])
        if str(self.out).startswith("/mnt/") and re.match(r"/mnt/[a-z]/", str(self.out)):
            log.warning("output_dir is on a Windows drive under WSL2 (%s). That is several "
                        "times slower; use a Linux path such as ~/work.", self.out)
        if not self.dry_run:
            ver = self.asp_version()
            self.meta["asp_version"] = ver
            log.info("ASP %s, %d threads, %.0f GB RAM", ver or "(version unknown)",
                     self.threads, ram_gb())

    def asp_version(self) -> str:
        try:
            txt = subprocess.run(["point2dem", "--version"], capture_output=True,
                                 text=True, timeout=60).stdout
            m = re.search(r"(\d+\.\d+\.\d+)", txt)
            return m.group(1) if m else ""
        except (OSError, subprocess.TimeoutExpired):
            return ""

    # -- step 0 ----------------------------------------------------------
    def step_prepare(self) -> None:
        from rasterio.warp import transform_bounds
        c = self.cfg
        base = Path(c["base_dem"]).resolve()
        if c["aoi_lonlat"]:
            aoi = tuple(float(v) for v in c["aoi_lonlat"])
        else:
            aoi = raster_bounds_lonlat(base)
            log.warning("No aoi_lonlat given: using the base DEM's extent %s", aoi)
        if aoi[0] >= aoi[2] or aoi[1] >= aoi[3]:
            raise PipelineError(f"aoi_lonlat must be [min_lon, min_lat, max_lon, max_lat]: {aoi}")
        lon_c, lat_c = (aoi[0] + aoi[2]) / 2, (aoi[1] + aoi[3]) / 2
        epsg = utm_epsg(lon_c, lat_c)
        box_utm = transform_bounds("EPSG:4326", f"EPSG:{epsg}", *aoi, densify_pts=21)
        ds = c["dem_spacing"]
        dem_win = snap_box(box_utm, ds)
        # Mapproject a margin around the AOI: stereo erodes the edges.
        map_win = snap_box(box_utm, ds, pad=max(200.0, 40 * ds))
        width_km = (dem_win[2] - dem_win[0]) / 1000
        height_km = (dem_win[3] - dem_win[1]) / 1000

        # Disk estimate: ~ 90 bytes per mapprojected pixel at the peak of stereo
        # (images, disparities, point cloud, aligned point cloud).
        npx = ((map_win[2] - map_win[0]) / c["map_gsd"]) * ((map_win[3] - map_win[1]) / c["map_gsd"])
        est = npx * 90
        self.meta.update(aoi_lonlat=aoi, epsg=epsg, dem_win=dem_win, map_win=map_win,
                         disk_estimate_gb=round(est / 1024 ** 3, 1))
        log.info("AOI %.2f x %.2f km, EPSG:%d, %.0f Mpx at %.2f m, peak disk about %s",
                 width_km, height_km, epsg, npx / 1e6, c["map_gsd"], human_gb(est))
        if est > c["disk_budget_gb"] * 1024 ** 3:
            raise PipelineError(
                f"Estimated peak disk use {human_gb(est)} exceeds disk_budget_gb "
                f"{c['disk_budget_gb']}. Shrink the AOI or raise map_gsd.")

        # Crop the base DEM with a context margin, convert it to ellipsoid
        # heights, fill holes, and make a smoothed copy for mapprojection.
        m = c["base_context_deg"]
        crop = self.d["base"] / "base_crop.tif"
        self.r.run(["gdalwarp", "-overwrite", "-te", aoi[0] - m, aoi[1] - m, aoi[2] + m, aoi[3] + m,
                    "-te_srs", "EPSG:4326", "-r", "bilinear", "-ot", "Float32",
                    "-dstnodata", NODATA, "-co", "COMPRESS=DEFLATE", "-co", "TILED=YES",
                    base, crop], "crop_base")
        vertical = c["base_dem_vertical"].lower()
        if vertical in ("egm2008", "egm96"):
            self.r.run(["dem_geoid", "--geoid", vertical.upper(), "--reverse-adjustment",
                        "--threads", self.threads, crop, "-o", self.d["base"] / "base_ell"],
                       "base_to_ellipsoid")
            ell = self.d["base"] / "base_ell-adj.tif"
        elif vertical == "ellipsoid":
            ell = crop
        else:
            raise PipelineError("base_dem_vertical must be egm2008, egm96 or ellipsoid")
        filled = self.d["base"] / "base_ell_filled.tif"
        self.r.run(["dem_mosaic", "--hole-fill-length", 400, "--threads", self.threads,
                    ell, "-o", filled], "base_fill")
        smooth = self.d["base"] / "base_ell_smooth.tif"
        self.r.run(["dem_mosaic", "--dem-blur-sigma", 2, "--threads", self.threads,
                    filled, "-o", smooth], "base_smooth")
        if not self.dry_run:
            require_file(smooth, "smoothed base DEM")

        # Optional CCD artifact correction (WorldView-1/2 before May 2022 only).
        imgs = {"left": Path(c["left_img"]).resolve(), "right": Path(c["right_img"]).resolve()}
        if c["wv_correct"]:
            for side in ("left", "right"):
                outp = self.d["base"] / f"{side}_wvc.tif"
                self.r.run(["wv_correct", imgs[side], Path(c[f"{side}_xml"]).resolve(), outp],
                           f"wv_correct_{side}")
                imgs[side] = outp
        self.meta["images"] = {k: str(v) for k, v in imgs.items()}
        self.save_meta()

    # -- step 1 ----------------------------------------------------------
    def step_align(self) -> None:
        c, m = self.cfg, self.meta
        win = m["map_win"]
        pad = 2000.0
        cmd = ["bundle_adjust", "-t", c["session"],
               m["images"]["left"], m["images"]["right"],
               Path(c["left_xml"]).resolve(), Path(c["right_xml"]).resolve(),
               "-o", self.d["ba"] / "run", "--threads", self.threads,
               "--num-passes", 2,
               # Points outside the AOI (plus a margin) are treated as outliers,
               # so the adjustment fits the area that matters.
               "--proj-str", utm_proj(m["epsg"]),
               "--proj-win", win[0] - pad, win[1] - pad, win[2] + pad, win[3] + pad,
               ] + c["extra_bundle_adjust_args"]
        self.r.run(cmd, "bundle_adjust")
        if self.dry_run:
            return
        conv = self.d["ba"] / "run-convergence_angles.txt"
        angle = None
        if conv.exists():
            for line in conv.read_text().splitlines():
                parts = line.split()
                if line.startswith("#") or len(parts) < 6:
                    continue
                angle = float(parts[-3])  # 50th percentile
        m["convergence_angle_deg"] = angle
        if angle is None:
            log.warning("No convergence angle reported: check the bundle_adjust log.")
        elif angle < 10:
            log.warning("Median convergence angle %.1f deg is low (< 10): heights will be "
                        "noisy. 15-45 deg is ideal.", angle)
        elif angle > 50:
            log.warning("Median convergence angle %.1f deg is high (> 50): expect occlusion "
                        "holes in steep or built-up terrain.", angle)
        else:
            log.info("Median convergence angle %.1f deg", angle)
        self.save_meta()

    # -- step 2 ----------------------------------------------------------
    def step_mapproject(self) -> None:
        c, m = self.cfg, self.meta
        win = m["map_win"]
        dem = self.d["base"] / "base_ell_smooth.tif"
        for side in ("left", "right"):
            outp = self.d["map"] / f"{side}_map.tif"
            self.r.run(["mapproject", "-t", c["session"],
                        "--t_srs", utm_proj(m["epsg"]), "--tr", c["map_gsd"],
                        "--t_projwin", *win,
                        "--bundle-adjust-prefix", self.d["ba"] / "run",
                        "--threads", self.threads] + c["extra_mapproject_args"] +
                       [dem, m["images"][side], Path(c[f"{side}_xml"]).resolve(), outp],
                       f"mapproject_{side}")
            if not self.dry_run:
                require_file(outp, f"{side} mapprojected image")

    # -- step 3 ----------------------------------------------------------
    def step_stereo(self) -> None:
        c = self.cfg
        # MGM needs a few GB per process; spread the threads accordingly.
        # A failed earlier attempt may have left partial files; start clean.
        if not self.dry_run:
            for p in self.d["stereo"].glob("*"):
                remove(p)
        procs = max(1, min(self.threads // 2, int(ram_gb() // 6)))
        tpp = max(1, self.threads // procs)
        cmd = ["parallel_stereo", "-t", c["session"],
               "--stereo-algorithm", c["stereo_algorithm"],
               "--subpixel-mode", c["subpixel_mode"],
               "--alignment-method", "none",          # images are already mapprojected
               "--corr-seed-mode", 1,
               "--bundle-adjust-prefix", self.d["ba"] / "run",
               "--processes", procs, "--threads-multiprocess", tpp,
               "--threads-singleprocess", self.threads,
               # Delete the per-tile correlation folders at the end and keep
               # only the point cloud, the left image and the logs.
               "--keep-only", "-PC.tif -L.tif .txt",
               ] + c["extra_stereo_args"] + [
               self.d["map"] / "left_map.tif", self.d["map"] / "right_map.tif",
               Path(c["left_xml"]).resolve(), Path(c["right_xml"]).resolve(),
               self.d["stereo"] / "run", self.d["base"] / "base_ell_smooth.tif"]
        self.r.run(cmd, "parallel_stereo")
        if not self.dry_run:
            require_file(self.d["stereo"] / "run-PC.tif", "stereo point cloud")

    # -- step 4 ----------------------------------------------------------
    def point2dem(self, cloud: Path, prefix: Path, name: str, errorimage: bool) -> None:
        c, m = self.cfg, self.meta
        cmd = ["point2dem", "--t_srs", utm_proj(m["epsg"]), "--tr", c["dem_spacing"],
               "--t_projwin", *m["dem_win"], "--gdal-tap",
               "--nodata-value", NODATA, "--threads", self.threads, "-o", prefix]
        if errorimage:
            cmd.append("--errorimage")
        self.r.run(cmd + c["extra_point2dem_args"] + [cloud], name)

    def step_dem(self) -> None:
        self.point2dem(self.d["stereo"] / "run-PC.tif", self.d["dem"] / "raw", "point2dem",
                       errorimage=True)
        if self.dry_run:
            return
        require_file(self.d["dem"] / "raw-DEM.tif", "stereo DEM")
        err, _ = read_band(self.d["dem"] / "raw-IntersectionErr.tif")
        med, nmad, n = robust_stats(err.ravel())
        c = self.cfg
        thr = min(c["tri_error_max_m"], max(c["tri_error_min_m"], med + c["tri_error_k"] * nmad))
        self.meta.update(tri_error_median_m=med, tri_error_nmad_m=nmad, tri_error_threshold_m=thr)
        log.info("Triangulation error: median %.2f m, NMAD %.2f m -> mask above %.2f m",
                 med, nmad, thr)
        self.save_meta()

    # -- step 5 ----------------------------------------------------------
    def dem_vs_ref(self, dem: Path, ref: Path) -> dict:
        """Median and NMAD of (dem - ref) on the dem grid, ref resampled cubic."""
        import numpy as np
        import rasterio
        from rasterio.warp import reproject, Resampling
        a, prof = read_band(dem)
        b = np.full(a.shape, np.nan, dtype="float32")
        with rasterio.open(ref) as rs:
            reproject(rasterio.band(rs, 1), b, src_nodata=rs.nodata, dst_nodata=np.nan,
                      dst_transform=prof["transform"], dst_crs=prof["crs"],
                      resampling=Resampling.cubic)
        med, nmad, n = robust_stats((a - b).ravel())
        return {"median_m": med, "nmad_m": nmad, "n": n}

    def step_coreg(self) -> None:
        c, m = self.cfg, self.meta
        raw = self.d["dem"] / "raw-DEM.tif"
        chosen = raw
        if not c["coregister"]:
            m["dem_choice"] = str(chosen)
            self.save_meta()
            return
        win = m["dem_win"]
        ref30 = self.d["align"] / "ref_30m.tif"
        src30 = self.d["align"] / "src_30m.tif"
        common = ["gdalwarp", "-overwrite", "-t_srs", f"EPSG:{m['epsg']}", "-tr", 30, 30,
                  "-te", *win, "-dstnodata", NODATA, "-ot", "Float32"]
        self.r.run(common + ["-r", "cubic", self.d["base"] / "base_ell_filled.tif", ref30],
                   "coreg_ref30")
        self.r.run(common + ["-r", "average", raw, src30], "coreg_src30")
        # Nuth & Kaab needs the reference grid no coarser than the source: both 30 m.
        self.r.run(["pc_align", "--alignment-method", "nuth", "--compute-translation-only",
                    "--max-displacement", c["coreg_max_displacement_m"],
                    "--threads", self.threads, ref30, src30, "-o", self.d["align"] / "run"],
                   "pc_align_nuth")
        transform = self.d["align"] / "run-transform.txt"
        mode = c["coreg_mode"]
        if mode == "auto":
            mode = "vertical" if self.base_res_m() > 5 * c["dem_spacing"] else "full"
        ned = None
        if not self.dry_run:
            ned = self.read_ned(self.r.last_log)
            m.update(coreg_mode=mode, coreg_ned_m=ned)
            log.info("Nuth & Kaab shift (north, east, down): %s m -> applying %s",
                     ", ".join(f"{v:+.2f}" for v in ned) if ned else "?", mode)
            if mode == "vertical":
                if ned is None:
                    raise PipelineError(f"Could not read the shift from {self.r.last_log}")
                transform = self.vertical_transform(ned[2], self.d["align"] / "vertical-transform.txt")
        # Apply the transform to the full point cloud and grid it again on the
        # same 2 m grid (one gridding, no DEM-to-DEM resampling).
        self.r.run(["pc_align", "--max-displacement", -1, "--num-iterations", 0,
                    "--initial-transform", transform, "--save-transformed-source-points",
                    "--threads", self.threads, ref30, self.d["stereo"] / "run-PC.tif",
                    "-o", self.d["align"] / "apply"], "pc_align_apply")
        self.point2dem(self.d["align"] / "apply-trans_source.tif", self.d["dem"] / "aligned",
                       "point2dem_aligned", errorimage=False)
        if self.dry_run:
            return
        aligned = require_file(self.d["dem"] / "aligned-DEM.tif", "aligned DEM")
        shift = self.read_translation(transform)
        before = self.dem_vs_ref(raw, ref30)
        after = self.dem_vs_ref(aligned, ref30)
        log.info("vs base DEM before: median %+.2f m NMAD %.2f m | after: median %+.2f m "
                 "NMAD %.2f m | shift %.2f m", before["median_m"], before["nmad_m"],
                 after["median_m"], after["nmad_m"], shift)
        better = (after["nmad_m"] <= before["nmad_m"] * 1.02 and
                  abs(after["median_m"]) <= abs(before["median_m"]) + 0.1)
        if better:
            chosen = aligned
            # Move the cameras the same way, so the ortho matches the moved DEM.
            if c["make_ortho"]:
                self.r.run(["bundle_adjust", "-t", c["session"],
                            m["images"]["left"], m["images"]["right"],
                            Path(c["left_xml"]).resolve(), Path(c["right_xml"]).resolve(),
                            "--input-adjustments-prefix", self.d["ba"] / "run",
                            "--initial-transform", transform, "--apply-initial-transform-only",
                            "-o", self.d["ba_aligned"] / "run"], "ba_apply_transform")
                m["ortho_ba_prefix"] = str(self.d["ba_aligned"] / "run")
        else:
            log.warning("Co-registration did not improve the fit to the base DEM; keeping "
                        "the unaligned DEM.")
        m.update(coreg_shift_m=shift, coreg_before=before, coreg_after=after,
                 coreg_applied=better, dem_choice=str(chosen))
        self.save_meta()

    def base_res_m(self) -> float:
        import rasterio
        with rasterio.open(self.d["base"] / "base_ell_filled.tif") as ds:
            res = abs(ds.transform.a)
            if ds.crs and ds.crs.is_geographic:
                lat = (self.meta["aoi_lonlat"][1] + self.meta["aoi_lonlat"][3]) / 2
                res *= 111320.0 * math.cos(math.radians(lat))
        return res

    @staticmethod
    def read_ned(logfile) -> list | None:
        if not logfile or not Path(logfile).exists():
            return None
        mt = re.search(r"Translation vector \(North-East-Down, meters\): Vector3\(([^,]+),([^,]+),([^)]+)\)",
                       Path(logfile).read_text(errors="replace"))
        return [float(v) for v in mt.groups()] if mt else None

    def vertical_transform(self, down_m: float, path: Path) -> Path:
        """A pc_align-style 4x4 ECEF transform that moves points by down_m along
        the local vertical at the AOI centre (positive = down)."""
        aoi = self.meta["aoi_lonlat"]
        lat = math.radians((aoi[1] + aoi[3]) / 2)
        lon = math.radians((aoi[0] + aoi[2]) / 2)
        up = (math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat))
        t = [-down_m * u for u in up]
        path.write_text("\n".join([f"1 0 0 {t[0]:.6f}", f"0 1 0 {t[1]:.6f}",
                                   f"0 0 1 {t[2]:.6f}", "0 0 0 1"]) + "\n")
        return path

    @staticmethod
    def read_translation(path: Path) -> float:
        rows = [[float(v) for v in line.split()] for line in path.read_text().splitlines()
                if line.strip() and not line.startswith("#")]
        if len(rows) < 3:
            return float("nan")
        return math.sqrt(sum(rows[i][3] ** 2 for i in range(3)))

    # -- step 6 ----------------------------------------------------------
    def step_cleanup(self) -> None:
        if self.cfg["keep_intermediates"] or self.dry_run:
            log.info("keep_intermediates is on: nothing deleted.")
            return
        freed = 0
        # Keep the stereo logs, drop everything else (point cloud, disparities,
        # correlation cache, aligned images).
        logs = self.out / "logs" / "asp_stereo"
        logs.mkdir(parents=True, exist_ok=True)
        for p in sorted(self.d["stereo"].glob("*")):
            if p.is_file() and p.suffix == ".txt":
                shutil.move(str(p), logs / p.name)
            else:
                freed += remove(p)
        freed += remove(self.d["align"] / "apply-trans_source.tif")
        for p in self.d["map"].glob("*.tif"):
            freed += remove(p)
        self.meta["freed_by_cleanup_gb"] = round(freed / 1024 ** 3, 2)
        log.info("Cleanup freed %s; work folder now %s", human_gb(freed),
                 human_gb(dir_size(self.out)))
        self.save_meta()

    # -- step 7 ----------------------------------------------------------
    def step_finalize(self) -> None:
        import numpy as np
        import rasterio
        from rasterio.warp import reproject, Resampling
        c, m = self.cfg, self.meta
        if self.dry_run:
            log.info("(dry run) finalize: mask, fill, blend, COGs")
            return
        dem_path = Path(m["dem_choice"])
        dem, prof = read_band(dem_path)
        # The error image comes from the first gridding; put it on the DEM's grid
        # (identical unless co-registration moved the DEM).
        err = np.full(dem.shape, np.nan, dtype="float32")
        with rasterio.open(self.d["dem"] / "raw-IntersectionErr.tif") as es:
            reproject(rasterio.band(es, 1), err, src_nodata=es.nodata, dst_nodata=np.nan,
                      dst_transform=prof["transform"], dst_crs=prof["crs"],
                      resampling=Resampling.nearest)
        valid0 = np.isfinite(dem)
        bad = np.isfinite(err) & (err > m["tri_error_threshold_m"])
        dem[bad] = np.nan
        stereo_valid = np.isfinite(dem)
        m["stereo_coverage_pct"] = round(100.0 * stereo_valid.mean(), 2)
        m["masked_by_tri_error_pct"] = round(100.0 * (bad & valid0).mean(), 2)
        log.info("Stereo coverage %.1f %% of the AOI (%.1f %% removed by the error filter)",
                 m["stereo_coverage_pct"], m["masked_by_tri_error_pct"])
        if m["stereo_coverage_pct"] < 20:
            log.warning("Less than 20 %% of the AOI has stereo heights: check clouds, "
                        "the convergence angle and the mapprojected images.")
        stereo_only = self.d["final"] / "work_stereo_only.tif"
        write_band(stereo_only, dem, prof)

        filled = self.d["final"] / "work_filled.tif"
        self.r.run(["dem_mosaic", "--hole-fill-length", c["hole_fill_px"],
                    "--threads", self.threads, stereo_only, "-o", filled], "fill_holes")
        # Base DEM (ellipsoid, unsmoothed) on the same grid, for the big gaps.
        base_grid = np.full(dem.shape, np.nan, dtype="float32")
        with rasterio.open(self.d["base"] / "base_ell_filled.tif") as bs:
            reproject(rasterio.band(bs, 1), base_grid, src_nodata=bs.nodata, dst_nodata=np.nan,
                      dst_transform=prof["transform"], dst_crs=prof["crs"],
                      resampling=Resampling.cubic)
        base_tif = self.d["final"] / "work_base_on_grid.tif"
        write_band(base_tif, base_grid, prof)
        fused = self.d["final"] / "work_fused.tif"
        self.r.run(["dem_mosaic", "--priority-blending-length", c["blend_px"],
                    "--threads", self.threads, filled, base_tif, "-o", fused], "blend_base")
        require_file(fused, "fused DEM")

        # Source mask: 1 = stereo, 2 = interpolated hole, 3 = base DEM.
        fill_arr, _ = read_band(filled)
        mask = np.full(dem.shape, 3, dtype="uint8")
        mask[np.isfinite(fill_arr)] = 2
        mask[stereo_valid] = 1
        write_band(self.d["final"] / "work_source_mask.tif", mask, prof, nodata=0, dtype="uint8")

        ell = self.d["final"] / "dem_2m_ellipsoid.tif"
        self.cog(fused, ell)
        self.r.run(["dem_geoid", "--geoid", "EGM2008", "--threads", self.threads, fused,
                    "-o", self.d["final"] / "work_egm2008"], "to_egm2008")
        self.cog(self.d["final"] / "work_egm2008-adj.tif", self.d["final"] / "dem_2m_egm2008.tif")
        self.cog(stereo_only, self.d["final"] / "dem_2m_stereo_only_ellipsoid.tif")
        self.cog(self.d["final"] / "work_source_mask.tif", self.d["final"] / "source_mask.tif",
                 resampling="NEAREST")
        if not c["keep_intermediates"]:
            for p in self.d["final"].glob("work_*"):
                remove(p)
        self.save_meta()

    def cog(self, src: Path, dst: Path, resampling: str = "AVERAGE") -> None:
        comp = self.cfg["cog_compression"].upper()
        opts = ["-co", f"COMPRESS={comp}", "-co", "BLOCKSIZE=512", "-co", "OVERVIEWS=AUTO",
                "-co", f"RESAMPLING={resampling}", "-co", "BIGTIFF=IF_SAFER"]
        if comp in ("DEFLATE", "LZW", "ZSTD"):
            opts += ["-co", "PREDICTOR=YES"]
        self.r.run(["gdal_translate", "-of", "COG"] + opts + [src, dst], f"cog_{dst.stem}")
        if not self.dry_run:
            require_file(dst, dst.name)

    # -- step 8 ----------------------------------------------------------
    def step_ortho(self) -> None:
        c, m = self.cfg, self.meta
        if not c["make_ortho"]:
            return
        prefix = m.get("ortho_ba_prefix", str(self.d["ba"] / "run"))
        tmp = self.d["final"] / "work_ortho.tif"
        self.r.run(["mapproject", "-t", c["session"], "--t_srs", utm_proj(m["epsg"]),
                    "--tr", c["map_gsd"], "--t_projwin", *m["dem_win"],
                    "--bundle-adjust-prefix", prefix, "--threads", self.threads,
                    "--ot", "UInt16",  # WorldView pan is 11-bit; float32 would double the size
                    self.d["final"] / "dem_2m_ellipsoid.tif", m["images"]["left"],
                    Path(c["left_xml"]).resolve(), tmp], "ortho_left")
        self.cog(tmp, self.d["final"] / f"ortho_left_{c['map_gsd']}m.tif")
        if not self.dry_run and not c["keep_intermediates"]:
            remove(tmp)

    # -- step 9 ----------------------------------------------------------
    def step_tiles(self) -> None:
        if self.dry_run:
            log.info("(dry run) tiles: %s", ", ".join(self.cfg["tiles"]))
            return
        if "quantized-mesh" in self.cfg["tiles"]:
            info = build_quantized_mesh(
                fine=self.d["final"] / "dem_2m_ellipsoid.tif",
                coarse=self.d["base"] / "base_ell_filled.tif",
                aoi=self.meta["aoi_lonlat"], out=self.d["tiles"] / "quantized-mesh",
                res_m=self.cfg["dem_spacing"],
                final_error=self.cfg["qmesh_final_max_error_m"])
            self.meta["quantized_mesh"] = info
        if "terrarium" in self.cfg["tiles"]:
            info = build_terrarium(
                dem=self.d["final"] / "dem_2m_egm2008.tif", aoi=self.meta["aoi_lonlat"],
                out=self.d["tiles"] / "terrarium", res_m=self.cfg["dem_spacing"],
                fmt=self.cfg["terrarium_format"], size=self.cfg["terrarium_tile_size"],
                zmin=self.cfg["terrarium_min_zoom"])
            self.meta["terrarium"] = info
        self.save_meta()

    # -- step 10 ---------------------------------------------------------
    def step_report(self) -> None:
        if self.dry_run:
            return
        m = dict(self.meta)
        m["config"] = {k: v for k, v in self.cfg.items()}
        m["peak_work_gb_seen"] = round(self.r.peak_work_bytes / 1024 ** 3, 2)
        m["final_work_gb"] = round(dir_size(self.out) / 1024 ** 3, 2)
        m["outputs"] = sorted(str(p.relative_to(self.out)) for p in self.d["final"].glob("*.tif"))
        (self.out / "quality_report.json").write_text(json.dumps(m, indent=2, default=str))
        log.info("Report: %s", self.out / "quality_report.json")

    # -- driver ----------------------------------------------------------
    def run(self, resume: bool, from_step: str | None, until: str | None) -> None:
        if from_step:
            self.reset_from(from_step)
        self.preflight()
        last = STEPS.index(until) if until else len(STEPS) - 1
        for step in STEPS[:last + 1]:
            if resume and self.done(step):
                log.info("== %s: already done, skipping", step)
                continue
            log.info("== %s", step)
            getattr(self, f"step_{step}")()
            self.mark(step)
        log.info("Finished. Final products in %s", self.d["final"])


# ---------------------------------------------------------------------------
# Quantized-mesh tiles (Cesium, geographic TMS, ellipsoid heights)
# ---------------------------------------------------------------------------

def _qm_tile_bounds(z: int, x: int, y: int):
    w = 180.0 / (1 << z)
    return (-180.0 + x * w, -90.0 + y * w, -180.0 + (x + 1) * w, -90.0 + (y + 1) * w)


def _qm_tile_range(z: int, aoi):
    w = 180.0 / (1 << z)
    x0 = int(math.floor((aoi[0] + 180.0) / w))
    x1 = int(math.floor((aoi[2] + 180.0) / w - 1e-12))
    y0 = int(math.floor((aoi[1] + 90.0) / w))
    y1 = int(math.floor((aoi[3] + 90.0) / w - 1e-12))
    nx, ny = (2 << z) - 1, (1 << z) - 1
    return max(0, x0), max(0, y0), min(nx, x1), min(ny, y1)


def _sample_grid(sources, bounds, crs, n, resampling):
    """Sample an n x n grid of point values whose outer samples lie exactly on
    the tile edges (so neighbouring tiles share their edge heights)."""
    import numpy as np
    import rasterio
    from rasterio.transform import from_bounds
    from rasterio.warp import reproject
    minx, miny, maxx, maxy = bounds
    dx, dy = (maxx - minx) / (n - 1), (maxy - miny) / (n - 1)
    transform = from_bounds(minx - dx / 2, miny - dy / 2, maxx + dx / 2, maxy + dy / 2, n, n)
    out = np.full((n, n), np.nan, dtype="float32")
    for path in sources:  # later sources win where they have data
        tmp = np.full((n, n), np.nan, dtype="float32")
        with rasterio.open(path) as ds:
            reproject(rasterio.band(ds, 1), tmp, src_nodata=ds.nodata, dst_nodata=np.nan,
                      dst_transform=transform, dst_crs=crs, resampling=resampling)
        ok = np.isfinite(tmp)
        out[ok] = tmp[ok]
    return out


def _fill_gaps(arr, reach: int = 16):
    """Interpolate small gaps from their neighbours; set what is left to 0 m
    (the ellipsoid). Low-zoom tiles reach far beyond the base DEM crop, and
    spreading its heights over a hemisphere would lift the whole ocean."""
    import numpy as np
    ok = np.isfinite(arr)
    if ok.all():
        return arr
    if not ok.any():
        return np.zeros_like(arr)
    from rasterio.fill import fillnodata
    filled = fillnodata(np.where(ok, arr, 0).astype("float32"), mask=ok.astype("uint8"),
                        max_search_distance=reach, smoothing_iterations=0)
    still = ~ok & (filled == 0)
    filled[still] = 0.0
    return filled


def build_quantized_mesh(fine: Path, coarse: Path, aoi, out: Path, res_m: float,
                         final_error: float) -> dict:
    """Cesium quantized-mesh-1.0 tiles with oct-encoded vertex normals.

    The mesh error per level follows Cesium's own level-of-detail rule
    (geometric error of a 65-sample heightmap tile), so Cesium never refines
    into a level that cannot add detail. The deepest level keeps the full
    2 m detail within final_error metres.
    """
    import numpy as np
    from pydelatin import Delatin
    from quantized_mesh_encoder import encode, VertexNormalsExtension
    from rasterio.warp import Resampling

    n = 257
    lat_c = (aoi[1] + aoi[3]) / 2
    res_deg = res_m / (111320.0 * max(0.2, math.cos(math.radians(lat_c))))
    # Deepest level: samples about as dense as the DEM (allow ~20 % oversampling).
    zmax = max(0, int(math.floor(math.log2(180.0 / (res_deg * (n - 1))) + 0.3)))
    level0_error = WGS84_A * 2 * math.pi * 0.25 / (65 * 2)
    if out.exists():  # this folder belongs to the pipeline: no stale tiles
        shutil.rmtree(out)
    out.mkdir(parents=True)
    available, count, total_bytes = [], 0, 0
    for z in range(zmax + 1):
        x0, y0, x1, y1 = _qm_tile_range(z, aoi)
        if z == 0:  # Cesium always loads both level-0 tiles
            x0, x1, y0, y1 = 0, 1, 0, 0
        available.append([{"startX": x0, "startY": y0, "endX": x1, "endY": y1}])
        max_err = final_error if z == zmax else max(final_error, level0_error / (1 << z))
        tile_deg = 180.0 / (1 << z)
        resampling = Resampling.average if tile_deg / (n - 1) > res_deg * 2 else Resampling.bilinear
        for x in range(x0, x1 + 1):
            for y in range(y0, y1 + 1):
                b = _qm_tile_bounds(z, x, y)
                # float32-exact bounds so edge vertices quantize to exactly 0 / 32767
                b = tuple(float(np.float32(v)) for v in b)
                h = _fill_gaps(_sample_grid([coarse, fine], b, "EPSG:4326", n, resampling))
                tin = Delatin(h.astype("float64"), max_error=max_err)
                verts, tris = tin.vertices, tin.triangles.astype("uint32")
                lon = np.float32(b[0]) + (verts[:, 0] / (n - 1)).astype("float32") * np.float32(b[2] - b[0])
                # pydelatin's vertex y counts from the bottom row (south).
                lat = np.float32(b[1]) + (verts[:, 1] / (n - 1)).astype("float32") * np.float32(b[3] - b[1])
                lon[verts[:, 0] == 0] = b[0]
                lon[verts[:, 0] == n - 1] = b[2]
                lat[verts[:, 1] == 0] = b[1]
                lat[verts[:, 1] == n - 1] = b[3]
                pos = np.column_stack([lon, lat, verts[:, 2]]).astype("float32")
                # Counter-clockwise winding seen from above (Cesium culls back faces).
                p0, p1, p2 = pos[tris[:, 0], :2], pos[tris[:, 1], :2], pos[tris[:, 2], :2]
                area = ((p1[:, 0] - p0[:, 0]) * (p2[:, 1] - p0[:, 1]) -
                        (p2[:, 0] - p0[:, 0]) * (p1[:, 1] - p0[:, 1]))
                if area.sum() < 0:
                    tris = tris[:, [0, 2, 1]]
                # Number the vertices in order of first use: the format's
                # high-water-mark index coding requires it (the encoder does not).
                flat = tris.ravel()
                _, first = np.unique(flat, return_index=True)
                order = flat[np.sort(first)]
                remap = np.empty(len(pos), dtype="uint32")
                remap[order] = np.arange(len(order), dtype="uint32")
                pos, tris = pos[order], remap[tris]
                path = out / str(z) / str(x) / f"{y}.terrain"
                path.parent.mkdir(parents=True, exist_ok=True)
                with open(path, "wb") as fh:
                    encode(fh, pos, tris, bounds=b,
                           extensions=(VertexNormalsExtension(positions=pos, indices=tris),))
                _check_qm_tile(path)
                count += 1
                total_bytes += path.stat().st_size
        log.info("  quantized-mesh z%d: %d tiles, max error %.2f m", z,
                 (x1 - x0 + 1) * (y1 - y0 + 1), max_err)
    layer = {
        "tilejson": "2.1.0", "name": "stereo2tiles", "version": "1.0.0",
        "format": "quantized-mesh-1.0", "scheme": "tms", "projection": "EPSG:4326",
        "tiles": ["{z}/{x}/{y}.terrain?v={version}"], "bounds": [-180, -90, 180, 90],
        "minzoom": 0, "maxzoom": zmax, "available": available,
        "extensions": ["octvertexnormals"],
        "attribution": "Stereo DEM from Maxar imagery (licensed); base: Copernicus DEM",
    }
    (out / "layer.json").write_text(json.dumps(layer, indent=1))
    log.info("quantized-mesh: %d tiles, %.1f MB, max zoom %d", count, total_bytes / 1e6, zmax)
    return {"tiles": count, "mb": round(total_bytes / 1e6, 1), "maxzoom": zmax}


def _check_qm_tile(path: Path) -> None:
    """Read back the header and edge lists: catches broken tiles early."""
    import struct
    data = path.read_bytes()
    if len(data) < 92:
        raise PipelineError(f"Truncated terrain tile {path}")
    min_h, max_h = struct.unpack_from("<ff", data, 24)
    nverts = struct.unpack_from("<I", data, 88)[0]
    if not (nverts >= 3 and min_h <= max_h and math.isfinite(min_h)):
        raise PipelineError(f"Bad terrain tile {path}: {nverts} vertices, h {min_h}..{max_h}")
    pos = 92 + nverts * 6
    if nverts > 65536:
        pos += (-pos) % 4
    ntri = struct.unpack_from("<I", data, pos)[0]
    isz = 4 if nverts > 65536 else 2
    codes = struct.unpack_from(f"<{ntri * 3}{'I' if isz == 4 else 'H'}", data, pos + 4)
    highest = 0
    for code in codes:  # high-water mark: no code may point past the next new vertex
        if code > highest:
            raise PipelineError(f"Terrain tile {path} has badly ordered indices")
        if code == 0:
            highest += 1
    pos += 4 + ntri * 3 * isz
    for edge in ("west", "south", "east", "north"):
        cnt = struct.unpack_from("<I", data, pos)[0]
        if cnt < 2:
            raise PipelineError(f"Terrain tile {path} has no {edge} edge vertices")
        pos += 4 + cnt * isz


# ---------------------------------------------------------------------------
# Terrarium tiles (Web Mercator XYZ, EGM2008 heights, alpha = no data)
# ---------------------------------------------------------------------------

def _merc_tile_bounds(z, x, y):
    half = math.pi * WGS84_A
    w = 2 * half / (1 << z)
    return (-half + x * w, half - (y + 1) * w, -half + (x + 1) * w, half - y * w)


def _merc_tile_range(z, aoi):
    def tx(lon):
        return int(math.floor((lon + 180.0) / 360.0 * (1 << z)))

    def ty(lat):
        lat = max(-85.0511, min(85.0511, lat))
        r = math.radians(lat)
        return int(math.floor((1 - math.log(math.tan(r) + 1 / math.cos(r)) / math.pi) / 2 * (1 << z)))
    lim = (1 << z) - 1
    return (max(0, tx(aoi[0])), max(0, ty(aoi[3])), min(lim, tx(aoi[2])), min(lim, ty(aoi[1])))


def build_terrarium(dem: Path, aoi, out: Path, res_m: float, fmt: str, size: int,
                    zmin) -> dict:
    import numpy as np
    import rasterio
    from PIL import Image
    from rasterio.transform import from_bounds
    from rasterio.warp import reproject, Resampling

    lat_c = (aoi[1] + aoi[3]) / 2
    # Web Mercator pixel size at the AOI's latitude: 2*pi*a*cos(lat) / (size * 2^z)
    zmax = int(math.floor(math.log2(2 * math.pi * WGS84_A * math.cos(math.radians(lat_c))
                                    / (size * res_m)) + 0.3))
    zmin = max(0, zmax - 6) if zmin is None else int(zmin)
    if out.exists():
        shutil.rmtree(out)
    out.mkdir(parents=True)
    ext = "webp" if fmt == "webp" else "png"
    count, total = 0, 0
    with rasterio.open(dem) as ds:
        for z in range(zmin, zmax + 1):
            x0, y0, x1, y1 = _merc_tile_range(z, aoi)
            px = 2 * math.pi * WGS84_A / (size * (1 << z))
            resampling = Resampling.average if px > 2 * res_m / max(0.2, math.cos(math.radians(lat_c))) \
                else Resampling.bilinear
            for x in range(x0, x1 + 1):
                for y in range(y0, y1 + 1):
                    b = _merc_tile_bounds(z, x, y)
                    h = np.full((size, size), np.nan, dtype="float32")
                    reproject(rasterio.band(ds, 1), h, src_nodata=ds.nodata, dst_nodata=np.nan,
                              dst_transform=from_bounds(*b, size, size), dst_crs="EPSG:3857",
                              resampling=resampling)
                    ok = np.isfinite(h)
                    if not ok.any():
                        continue
                    v = np.where(ok, h, 0).astype("float64") + 32768.0
                    v = np.clip(v, 0, 65535.996)
                    r = np.floor(v / 256.0)
                    g = np.floor(v) - r * 256.0
                    bl = np.floor((v - np.floor(v)) * 256.0)
                    rgba = np.dstack([r, g, bl, np.where(ok, 255, 0)]).astype("uint8")
                    path = out / str(z) / str(x) / f"{y}.{ext}"
                    path.parent.mkdir(parents=True, exist_ok=True)
                    img = Image.fromarray(rgba, "RGBA")
                    if ext == "webp":
                        img.save(path, "WEBP", lossless=True, quality=100, method=4)
                    else:
                        img.save(path, "PNG", compress_level=6)
                    count += 1
                    total += path.stat().st_size
            log.info("  terrarium z%d done", z)
    tj = {"tilejson": "3.0.0", "name": "stereo2tiles terrarium", "encoding": "terrarium",
          "tiles": [f"{{z}}/{{x}}/{{y}}.{ext}"], "minzoom": zmin, "maxzoom": zmax,
          "bounds": list(aoi), "tileSize": size, "vertical_datum": "EGM2008"}
    (out / "tilejson.json").write_text(json.dumps(tj, indent=1))
    log.info("terrarium: %d tiles, %.1f MB, zoom %d-%d", count, total / 1e6, zmin, zmax)
    return {"tiles": count, "mb": round(total / 1e6, 1), "minzoom": zmin, "maxzoom": zmax}


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------

def parse_args(argv=None):
    p = argparse.ArgumentParser(
        description="WorldView stereo pair -> 2 m DEM -> quantized-mesh / Terrarium tiles",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("--config", help="JSON file with any CONFIG keys (overrides the header)")
    for key, val in CONFIG.items():
        flag = "--" + key.replace("_", "-")
        if key.startswith("extra_"):
            p.add_argument(flag, default=None, metavar="'ARGS'",
                           help="one quoted string, e.g. --extra-stereo-args='--corr-kernel 7 7'")
        elif key == "terrarium_min_zoom":
            p.add_argument(flag, type=int, default=None)
        elif isinstance(val, bool):
            p.add_argument(flag, type=lambda s: s.lower() in ("1", "true", "yes", "on"),
                           default=None, metavar="BOOL")
        elif isinstance(val, list) or key == "aoi_lonlat":
            p.add_argument(flag, nargs="+", default=None)
        elif isinstance(val, (int, float)) and not isinstance(val, bool):
            p.add_argument(flag, type=type(val), default=None)
        else:
            p.add_argument(flag, default=None)
    p.add_argument("--resume", action="store_true", help="skip steps already finished")
    p.add_argument("--from-step", choices=STEPS, help="re-run from this step on")
    p.add_argument("--until", choices=STEPS, help="stop after this step")
    p.add_argument("--dry-run", action="store_true", help="print the commands only")
    return p.parse_args(argv)


def build_config(args) -> dict:
    cfg = dict(CONFIG)
    if args.config:
        cfg.update(json.loads(Path(args.config).read_text()))
    for key in CONFIG:
        val = getattr(args, key, None)
        if val is not None:
            cfg[key] = shlex.split(val) if key.startswith("extra_") else val
    for key in CONFIG:
        if key.startswith("extra_") and isinstance(cfg[key], str):
            cfg[key] = shlex.split(cfg[key])
    if cfg["aoi_lonlat"] is not None:
        cfg["aoi_lonlat"] = [float(v) for v in cfg["aoi_lonlat"]]
        if len(cfg["aoi_lonlat"]) != 4:
            raise SystemExit("--aoi-lonlat needs 4 numbers: min_lon min_lat max_lon max_lat")
    if isinstance(cfg["tiles"], str):
        cfg["tiles"] = [cfg["tiles"]]
    cfg["tiles"] = [t for t in cfg["tiles"] if t and t != "none"]
    for t in cfg["tiles"]:
        if t not in ("quantized-mesh", "terrarium"):
            raise SystemExit(f"Unknown tile format {t!r}: use quantized-mesh, terrarium or none")
    return cfg


def main(argv=None) -> int:
    args = parse_args(argv)
    cfg = build_config(args)
    pipe = Pipeline(cfg, dry_run=args.dry_run)

    def on_signal(signum, _frame):
        pipe.r.kill()
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, on_signal)
    try:
        pipe.run(resume=args.resume, from_step=args.from_step, until=args.until)
    except PipelineError as e:
        log.error("%s", e)
        log.error("Fix the cause, then re-run with --resume to continue from this step.")
        return 1
    except KeyboardInterrupt:
        pipe.r.kill()
        log.error("Interrupted. Re-run with --resume to continue.")
        return 130
    return 0


if __name__ == "__main__":
    sys.exit(main())

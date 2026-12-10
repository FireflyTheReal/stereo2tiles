#!/usr/bin/env python3
"""Compare stereo2tiles DEMs with the MVS benchmark lidar DSM (0.3 m, UTM 21S,
WGS84 ellipsoid heights). Usage: compare_lidar.py <output_dir> <lidar.tif>"""
import sys
from pathlib import Path

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject


def on_grid(path: Path, transform, crs, shape, resampling) -> np.ndarray:
    out = np.full(shape, np.nan)
    with rasterio.open(path) as ds:
        reproject(rasterio.band(ds, 1), out, src_nodata=ds.nodata, dst_nodata=np.nan,
                  dst_transform=transform, dst_crs=crs, resampling=resampling)
    return out


def report(label: str, dem: np.ndarray, ref: np.ndarray, common: np.ndarray) -> None:
    """Statistics on the cells every DEM and the lidar have (same cells for each row)."""
    d = dem[common] - ref[common]
    med = np.median(d)
    nmad = 1.4826 * np.median(np.abs(d - med))
    cover = 100 * np.isfinite(dem[np.isfinite(ref)]).mean()
    print(f"{label:<28} cover {cover:5.1f} %  median {med:+6.2f} m  NMAD {nmad:5.2f} m  "
          f"RMSE {np.sqrt(np.mean(d ** 2)):6.2f} m  |err|<1 m {100 * np.mean(np.abs(d) < 1):5.1f} %  "
          f"<2 m {100 * np.mean(np.abs(d) < 2):5.1f} %")


def main() -> int:
    out, lidar = Path(sys.argv[1]), Path(sys.argv[2])
    grid_src = out / "final/dem_2m_stereo_only_ellipsoid.tif"
    with rasterio.open(grid_src) as ds:
        transform, crs, shape = ds.transform, ds.crs, (ds.height, ds.width)
    # Everything on the stereo DEM's 2 m grid: the 0.3 m lidar averaged into each
    # cell, the other DEMs resampled bilinearly (Copernicus too, so it is judged
    # at the same 2 m detail as the stereo DEM).
    ref = on_grid(lidar, transform, crs, shape, Resampling.average)
    rows = []
    for rel, label in [("final/dem_2m_stereo_only_ellipsoid.tif", "stereo only (2 m)"),
                       ("final/dem_2m_ellipsoid.tif", "fused (stereo + base)"),
                       ("dem/raw-DEM.tif", "before co-registration"),
                       ("base/base_ell_filled.tif", "Copernicus 30 m (base)")]:
        if (out / rel).exists():
            rows.append((label, on_grid(out / rel, transform, crs, shape, Resampling.bilinear)))
    common = np.isfinite(ref)
    for _, dem in rows:
        common &= np.isfinite(dem)
    print(f"DEM minus lidar DSM on {common.sum()} common 2 m cells "
          "(all WGS84 ellipsoid heights):")
    for label, dem in rows:
        report(label, dem, ref, common)
    print("Lower NMAD is better. Buildings and trees make DSM errors larger than on bare "
          "ground; the lidar was flown months after the images.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

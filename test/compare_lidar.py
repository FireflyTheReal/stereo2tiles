#!/usr/bin/env python3
"""Compare stereo2tiles DEMs with the MVS benchmark lidar DSM (0.3 m, UTM 21S,
WGS84 ellipsoid heights). Usage: compare_lidar.py <output_dir> <lidar.tif>"""
import sys
from pathlib import Path

import numpy as np
import rasterio
from rasterio.warp import Resampling, reproject


def compare(dem_path: Path, lidar_path: Path, label: str) -> None:
    with rasterio.open(dem_path) as ds:
        dem = ds.read(1, masked=True).astype("float64").filled(np.nan)
        transform, crs = ds.transform, ds.crs
    ref = np.full(dem.shape, np.nan)
    with rasterio.open(lidar_path) as ls:
        # Average the 0.3 m lidar into each DEM cell (a 2 m cell sees many points).
        reproject(rasterio.band(ls, 1), ref, src_nodata=ls.nodata, dst_nodata=np.nan,
                  dst_transform=transform, dst_crs=crs, resampling=Resampling.average)
    lidar_cells = np.isfinite(ref)
    both = lidar_cells & np.isfinite(dem)
    if not both.any():
        print(f"{label:<28} no overlap with the lidar")
        return
    d = dem[both] - ref[both]
    med = np.median(d)
    nmad = 1.4826 * np.median(np.abs(d - med))
    print(f"{label:<28} cover {100 * both.sum() / lidar_cells.sum():5.1f} %  "
          f"median {med:+6.2f} m  NMAD {nmad:5.2f} m  RMSE {np.sqrt(np.mean(d ** 2)):6.2f} m  "
          f"|err|<1 m {100 * np.mean(np.abs(d) < 1):5.1f} %  <2 m {100 * np.mean(np.abs(d) < 2):5.1f} %")


def main() -> int:
    out, lidar = Path(sys.argv[1]), Path(sys.argv[2])
    print("DEM minus lidar DSM, on the lidar area (both WGS84 ellipsoid heights):")
    for rel, label in [("final/dem_2m_stereo_only_ellipsoid.tif", "stereo only (2 m)"),
                       ("final/dem_2m_ellipsoid.tif", "fused (stereo + base)"),
                       ("dem/raw-DEM.tif", "before co-registration"),
                       ("base/base_ell_filled.tif", "Copernicus 30 m (base)")]:
        p = out / rel
        if p.exists():
            compare(p, lidar, label)
    print("Lower NMAD is better. Buildings and trees make DSM errors larger than on bare "
          "ground; the lidar was flown months after the images.")
    return 0


if __name__ == "__main__":
    sys.exit(main())

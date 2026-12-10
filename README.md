# stereo2tiles

`stereo2tiles.py` turns a Maxar/WorldView stereo pair into a 2 m elevation model and web
terrain tiles, using the NASA Ames Stereo Pipeline (ASP) and GDAL. It runs on Linux,
WSL2 or macOS.

| Step | Tool | What it does |
|---|---|---|
| prepare | gdalwarp, dem_geoid, dem_mosaic | crop the base DEM (e.g. Copernicus 30 m), convert it to ellipsoid heights, fill and smooth it |
| align | bundle_adjust | refine both cameras from the images and their XML files |
| mapproject | mapproject | project both images onto the base DEM, same grid and box |
| stereo | parallel_stereo | `asp_mgm` with subpixel mode 9 → point cloud |
| dem | point2dem | 2 m DEM plus the triangulation error image |
| coreg | pc_align (Nuth & Kääb) | shift to the base DEM: heights only when the base DEM is coarse (`coreg_mode`), kept only if the fit improves |
| cleanup | — | delete the point clouds and correlation files at once |
| finalize | dem_mosaic, dem_geoid, gdal_translate | mask bad points, fill holes, blend in the base DEM, write COGs |
| ortho | mapproject | orthoimage on the new DEM (optional) |
| tiles | pydelatin, quantized-mesh-encoder, Pillow | Cesium quantized-mesh (with normals) and Terrarium WebP/PNG |
| report | — | `quality_report.json` |

Every step is checked and logged (`out/logs/`). A failed run resumes with `--resume`.
`--dry-run` prints the commands without running them.

## Use
```bash
pip install numpy rasterio pillow pydelatin quantized-mesh-encoder   # plus ASP and GDAL on PATH
python3 stereo2tiles.py --help
python3 stereo2tiles.py --left-img L.NTF --right-img R.NTF --left-xml L.XML --right-xml R.XML \
  --base-dem copernicus.tif --aoi-lonlat MIN_LON MIN_LAT MAX_LON MAX_LAT --output-dir out --resume
```
The configuration block at the top of the script lists every option.

## Outputs
- `out/final/`:
  - `dem_2m_ellipsoid.tif` and `dem_2m_egm2008.tif`: the DEM with ellipsoid heights
    and with EGM2008 (sea-level) heights
  - `dem_2m_stereo_only_ellipsoid.tif`: stereo heights only
  - `source_mask.tif`: where each height came from
  - `ortho_left_*.tif`: the orthoimage
- `out/tiles/quantized-mesh/`, with `layer.json`, for Cesium
- `out/tiles/terrarium/`, with `tilejson.json`, for Three.js and MapLibre

The result is a surface model: roofs and tree tops, as seen by the satellite.
Maxar licences usually forbid publishing elevation data derived from their images.

## Test
`test/run_buenos_aires_test.sh` runs the whole pipeline on a free WorldView-3 pair
(IARPA / JHU-APL Multi-View Stereo benchmark, San Fernando, Buenos Aires; approved for
public release) and compares the DEMs with the benchmark's lidar. See
`test/README-test.md`.

The GitHub workflow `.github/workflows/test.yml` runs the same test on a GitHub runner:
on pushes to `main`, or by hand from the Actions tab. You can read the results in three places:
- the run's summary page;
- the uploaded artifact;
- a small `results/run-<n>` branch with the reports and logs.

Data citation: "A Multiple View Stereo Benchmark for Satellite Imagery", IEEE AIPR
Workshop 2016; imagery courtesy of DigitalGlobe.

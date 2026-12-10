# Testing stereo2tiles.py on free WorldView-3 data

The test runs the whole pipeline on a real WorldView-3 stereo pair over San
Fernando (Buenos Aires) and compares the result with airborne lidar.

- **Data:** the IARPA / JHU-APL Multi-View Stereo benchmark, marked "Approved
  for Public Release; Distribution is Unlimited".
- **Area:** 2.3 × 2.4 km, mixed city, motorway and river.
- **Disk:** about 1.6 GB of downloads and 3 GB of work space.

Already checked: the downloads, the image–XML pairing, that the area is inside
both images, and that it is cloud-free.

On GitHub, the workflow `.github/workflows/test.yml` runs all of this without a
local install.

## 1. Install ASP and the Python tools (once)

### Mac (Apple Silicon or Intel)
```bash
# Miniforge = conda with the conda-forge channel only (ASP's docs say: no "defaults").
curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-MacOSX-$(uname -m).sh
bash Miniforge3-MacOSX-$(uname -m).sh -b -p "$HOME/miniforge3"
source "$HOME/miniforge3/bin/activate"

# ASP 3.7.0 in its own environment (command from ASP's installation docs; several GB).
conda config --set channel_priority flexible
conda create -y -n asp -c nasa-ames-stereo-pipeline -c usgs-astrogeology -c conda-forge stereo-pipeline=3.7.0

# A second, small environment for the script's Python side and GDAL.
conda create -y -n s2t -c conda-forge python=3.12 gdal rasterio pillow numpy
conda activate s2t
pip install pydelatin quantized-mesh-encoder
```

### Linux or WSL2
Download the Linux tarball for your CPU from
https://github.com/NeoGeographyToolkit/StereoPipeline/releases (for example
`StereoPipeline-3.7.0-2026-06-07-x86_64-Linux.tar.bz2`), extract it, and put its
`bin` folder on PATH. Then:
```bash
python3 -m venv ~/s2t && source ~/s2t/bin/activate
pip install numpy rasterio pillow pydelatin quantized-mesh-encoder
```
Under WSL2, work in a Linux folder (`~/...`), not under `/mnt/c`.

## 2. Run the test
```bash
# Mac: Python and GDAL from s2t, the ASP tools from asp (appended, so s2t's python3 wins)
source "$HOME/miniforge3/bin/activate" s2t
export PATH="$PATH:$HOME/miniforge3/envs/asp/bin"
point2dem --version        # should print "NASA Ames Stereo Pipeline 3.7.0 ..."

bash test/run_buenos_aires_test.sh      # from the repository folder
```
- **Where files go:** downloads to `~/stereo2tiles-test/data`, results to
  `~/stereo2tiles-test/out`. Set `WORK=/other/folder` to change this.
- **Run time:** expect roughly an hour on an M1. Most of it is `bundle_adjust`
  (interest points on the full images) and `parallel_stereo`.
- **If something fails:** the run stops with the tool's last log lines.
  Running the same command again resumes from that step.
- **Watching progress:** `tail -f ~/stereo2tiles-test/out/logs/pipeline.log`.

## 3. Read the result
`out/lidar_check.txt` lists median, NMAD and RMSE of each DEM minus the lidar:
- stereo only;
- fused (stereo + base DEM);
- before co-registration;
- Copernicus 30 m.

What to look for:
- The stereo DEM's NMAD should be well below Copernicus's on the same area.
- Co-registration should bring the median closer to 0 than "before
  co-registration".
- `out/quality_report.json` has the convergence angle (about 22° for this pair),
  the triangulation-error threshold, stereo coverage, disk use, and the tile
  counts.

To view the terrain in Cesium, serve the tiles and point Cesium at them:
```bash
cd ~/stereo2tiles-test/out/tiles && python3 -m http.server 8000
```
Use `http://localhost:8000/quantized-mesh/` with `requestVertexNormals: true`.

If a step fails, its log in `out/logs/` shows why.

Citation for the data: "A Multiple View Stereo Benchmark for Satellite Imagery",
IEEE AIPR Workshop 2016; imagery courtesy of DigitalGlobe.

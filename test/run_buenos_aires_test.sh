#!/usr/bin/env bash
# End-to-end test of stereo2tiles.py on free WorldView-3 data with lidar truth.
#
# Data: IARPA / JHU-APL Multi-View Stereo benchmark (San Fernando, Buenos Aires),
# "Approved for Public Release; Distribution is Unlimited". Cite: "A Multiple
# View Stereo Benchmark for Satellite Imagery", IEEE AIPR 2016; imagery courtesy
# of DigitalGlobe (Maxar).
#
# Pair: in-track stereo of 18 Dec 2015, about 22 deg convergence, both views
# near nadir (70-71 deg elevation), 0.34 m pixels, no clouds.
#
# Needs: ASP (bundle_adjust, parallel_stereo, ... on PATH), GDAL, python3 with
# numpy rasterio pillow pydelatin quantized-mesh-encoder. About 4 GB of disk.
# Run from any folder:  bash run_buenos_aires_test.sh
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
SCRIPT="$HERE/../stereo2tiles.py"
WORK="${WORK:-$HOME/stereo2tiles-test}"
S3="https://spacenet-dataset.s3.amazonaws.com/Hosted-Datasets/MVS_dataset"
LEFT=18DEC15WV031000015DEC18140510-P1BS-500515572040_01_P001_________AAE_0AAAAABPABJ0
RIGHT=18DEC15WV031000015DEC18140544-P1BS-500515572060_01_P001_________AAE_0AAAAABPABJ0
COP=Copernicus_DSM_COG_10_S35_00_W059_00_DEM

mkdir -p "$WORK/data"
cd "$WORK/data"

fetch() {  # url file expected_bytes
  if [ -f "$2" ] && [ "$(wc -c < "$2" | tr -d ' ')" = "$3" ]; then
    echo "have $2"; return
  fi
  echo "downloading $2 ($(( $3 / 1000000 )) MB)"
  curl -fL --retry 3 -C - -o "$2" "$1"
  local got; got="$(wc -c < "$2" | tr -d ' ')"
  [ "$got" = "$3" ] || { echo "size mismatch for $2: $got != $3" >&2; exit 1; }
}

fetch "$S3/WV3/PAN/$LEFT.NTF"  left.NTF  752444295
fetch "$S3/WV3/PAN/$RIGHT.NTF" right.NTF 754030212
fetch "$S3/WV3/PAN/$LEFT.tar"  left.tar  "$(curl -fsI "$S3/WV3/PAN/$LEFT.tar"  | awk 'tolower($1)=="content-length:"{print $2}' | tr -d '\r')"
fetch "$S3/WV3/PAN/$RIGHT.tar" right.tar "$(curl -fsI "$S3/WV3/PAN/$RIGHT.tar" | awk 'tolower($1)=="content-length:"{print $2}' | tr -d '\r')"
fetch "https://copernicus-dem-30m.s3.amazonaws.com/$COP/$COP.tif" copernicus_glo30.tif 39102736
fetch "$S3/Challenge_Data_and_Software/Lidar_gt/Explorer.tif" lidar_explorer.tif 20124938

# The camera XML files are inside the small .tar archives.
for side in left right; do
  if [ ! -f "$side.XML" ]; then
    mkdir -p "tar_$side" && tar -xf "$side.tar" -C "tar_$side"
    xml="$(find "tar_$side" -path '*P001_PAN*' -name '*P1BS*.XML' | head -1)"
    [ -n "$xml" ] || { echo "no XML in $side.tar" >&2; exit 1; }
    cp "$xml" "$side.XML"
  fi
done

cd "$WORK"
# AOI: about 2.3 x 2.4 km around the benchmark's "Explorer" lidar area.
python3 "$SCRIPT" \
  --left-img data/left.NTF --right-img data/right.NTF \
  --left-xml data/left.XML --right-xml data/right.XML \
  --base-dem data/copernicus_glo30.tif --base-dem-vertical egm2008 \
  --aoi-lonlat -58.600 -34.500 -58.575 -34.478 \
  --output-dir out --disk-budget-gb 15 --resume "$@"

python3 "$HERE/compare_lidar.py" out data/lidar_explorer.tif | tee out/lidar_check.txt

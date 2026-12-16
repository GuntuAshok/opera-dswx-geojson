# opera-dswx-geojson

Command-line tool that reads a GeoJSON `FeatureCollection` of polygons, queries **NASA OPERA DSWx-HLS** (`OPERA_L3_DSWX-HLS_V1`) and **OPERA DSWx-S1** (`OPERA_L3_DSWX-S1_V1`) granules over a user-specified date range, streams windowed Cloud-Optimized GeoTIFF (`_B01_WTR.tif`) byte ranges, and writes a flat time-series GeoJSON (one feature per polygon × satellite acquisition).

## Authentication

A free [NASA Earthdata Login](https://urs.earthdata.nasa.gov/) account is required.

* **First run:** The CLI prompts for your Earthdata username and password and saves them automatically (`~/.netrc` on Linux/macOS, `%USERPROFILE%\_netrc` on Windows) for all subsequent runs.
* **Headless / CI:** Alternatively set `EARTHDATA_USERNAME` and `EARTHDATA_PASSWORD` environment variables.

## Running with `uv`

Run directly from GitHub without cloning:

```bash
uvx --from git+[https://github.com/](https://github.com/)<your-username>/opera-dswx-geojson opera-dswx-geojson
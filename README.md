# opera-dswx-geojson (`dswx`)

A simple command-line tool that measures **surface water spread area (WSA)** and **cloud/invalid coverage** inside your polygons over time using **NASA OPERA** satellite data (**DSWx-HLS** and **DSWx-S1**).

You give it a **GeoJSON** file of your waterbodies (lakes, reservoirs, wetlands) and one or more date ranges. It streams only the small area covering your polygons from NASA's cloud—without downloading huge satellite images—and saves clean **CSV** spreadsheets (both per-pass time series and per-date-range **HLS temporal mosaics**) you can open directly in Excel, QGIS, or any data tool.

## Quick Start (3 Steps)

1. **Create a free NASA Earthdata account** (one-time setup):
   Sign up at [https://urs.earthdata.nasa.gov/users/new](https://urs.earthdata.nasa.gov/users/new).

2. **Install the tool** using the Windows or Linux steps below (no Git or Python installation needed).

3. **Run the tool**:
   The very first time you run `dswx`, it will ask for your NASA Earthdata username and password and **save them automatically** so you won't have to type them again.

## Installation

You do **not** need to install Python or Git beforehand. We use a lightweight helper called `uv` that sets everything up automatically (using Python 3.12 for best compatibility).

### Windows

```powershell
uv tool install --python 3.12 https://github.com/guntuashok/opera-dswx-geojson/archive/refs/heads/main.zip
```

### Linux

```bash
uv tool install --python 3.12 https://github.com/<your-username>/opera-dswx-geojson/archive/refs/heads/main.zip
```

### Updating or Uninstalling Later

* **Get the latest version:**

  ```bash
  uv tool upgrade --reinstall opera-dswx-geojson
  ```

* **Remove the tool:**

  ```bash
  uv tool uninstall opera-dswx-geojson
  ```

## Preparing Your Input File

* Save your polygons as a **GeoJSON** file in standard latitude/longitude coordinates (**WGS84 / EPSG:4326**)—the default export format in QGIS and Google Earth.
* Only **Polygon** and **MultiPolygon** shapes are supported.
* If your polygons have a `name` column (and any other columns like `district` or `id`), the tool automatically keeps all of them in your output CSVs.

## How to Run

### Easiest Way (Guided Prompts)

Simply type:

```bash
dswx
```

The tool will ask you step-by-step for your input GeoJSON file path, one or more date ranges (`YYYY-MM-DD`), and whether you want to download polygon-clipped GeoTIFF water maps (including HLS temporal mosaics).

During processing, the terminal displays valid coverage and both water spread percentages (`clear_wsa` and `all_wsa`) for every pass and HLS mosaic, keeping the screen clean while writing exact areas in square meters and percentages to CSV.

### Running With Options in One Command

```bash
# Single date window: uses both HLS and Sentinel-1, prompts whether to download maps
dswx -i lakes.geojson --date-range 2026-05-01 2026-05-31

# Multiple date windows in one command without raster downloads (fully non-interactive)
dswx -i lakes.geojson --date-range 2025-05-01 2025-05-31 --date-range 2026-05-01 2026-05-31 --no-download-rasters

# Custom output path, HLS only, 2-day join window, and save clipped pass + mosaic GeoTIFF maps
dswx -i reservoirs.geojson -o results/reservoirs.csv --date-range 2026-05-01 2026-06-30 --source hls --join-tolerance-days 2 --download-rasters
```

### Available Options

| Option | Default | What it does |
| :--- | :--- | :--- |
| `-i`, `--input` | *(asks you)* | Path to your input GeoJSON file. |
| `-o`, `--output` | `<input>_dswx.csv` | Where to save the main time-series CSV spreadsheet. |
| `--date-range START END` | *(asks you)* | Date window in `YYYY-MM-DD YYYY-MM-DD` format. Repeat to query multiple separate windows in one run (results are combined into the same output files, with one HLS mosaic row per polygon per window). |
| `--source` | `hls` and `s1` | Choose `hls` (optical: Sentinel-2 & Landsat) and/or `s1` (radar: Sentinel-1). |
| `--dedup-tolerance-minutes` | `5` | Time window (minutes) used to avoid duplicate passes from the same satellite overpass. |
| `--join-tolerance-days` | `3` | Max days allowed between parts when stitching a polygon that crosses satellite grid lines. |
| `--download-rasters` / `--no-download-rasters` | *(asks you)* | Save small GeoTIFF water maps clipped strictly to each polygon (both per-pass maps and per-date-range HLS mosaic maps). If neither flag is passed, `dswx` asks interactively. |
| `--raster-dir` | `<output>_rasters/` | Custom folder for the clipped GeoTIFF maps (used when raster download is enabled). |
| `--help` | — | Displays full help and examples right in your terminal. |

## What Happens Behind the Scenes

1. **No giant downloads:** Instead of downloading full 109 km × 109 km satellite tiles, the tool reads only the exact pixels inside your polygon directly from NASA's cloud.

2. **Two Water Spread Area Metrics (30 m resolution):**
   Both open water (`clear_wsa`) and total detected water (`all_wsa`) are calculated for every pass—reported in both square meters (`*_sqm` in CSV) and as a percentage of **total polygon pixels** (`*_pct` in CSV and on screen, so `clear_wsa_pct <= all_wsa_pct <= valid_coverage_pct <= 100%`):

   * **DSWx-HLS (Optical — Sentinel-2 & Landsat 8/9):**
     * `clear_wsa`: *Open Water* (`1`)
     * `all_wsa`: *Open Water* (`1`) + *Partial Surface Water* (`2`)
     * `invalid`: *Snow/Ice* (`252`), *Cloud/Cloud Shadow* (`253`), *Ocean Mask* (`254`), and *Fill/NoData* (`255`)
   * **DSWx-S1 (Radar — Sentinel-1):**
     * `clear_wsa`: *Open Water* (`1`)
     * `all_wsa`: *Open Water* (`1`) + *Inundated Vegetation* (`3`)
     * `invalid`: *HAND Mask* (`250`), *Radar Layover/Shadow* (`251`), *Ocean Mask* (`254`), and *Fill/NoData* (`255`)

3. **Per-Date-Range HLS Temporal Mosaic (Max-Water Composite):**
   Whenever `hls` is enabled, all deduplicated HLS passes inside each requested date range are composited pixel-by-pixel using strict max-water priority:

   > `Open Water (1)` > `Partial Surface Water (2)` > `Not Water (0)` > `Cloud / Snow / Ocean (252–254)` > `Fill / NoData (255)`

   * A pixel becomes `1` if it was Open Water on at least one pass in the date range (`max_clear_wsa`).
   * A pixel becomes `1` or `2` if it was Open or Partial Water on at least one pass (`max_all_wsa`).
   * A pixel stays invalid only if it was never valid (`0`, `1`, or `2`) on any pass during the date range, showing true **post-mosaic cloud/invalid coverage**.
   * For polygons in tile overlap zones, passes from secondary tiles are nearest-neighbor aligned onto the primary tile grid before compositing.
   * For split multi-grid polygons, each disjoint part is mosaicked over the date range and then aggregated into a single whole-polygon mosaic row (any part with zero HLS passes in a date range is counted as invalid/unobserved area).

4. **Smart Deduplication & Tile Handling:**
   * **Rule 1 (Latest version wins):** If NASA reprocessed the same satellite pass, only the newest version is kept.
   * **Rule 2 (Tile overlap bonus):** If a polygon sits inside the ~9.8 km overlap between two neighboring satellite grids, the tool uses passes from **all** covering grids to give you more observation dates—while automatically removing same-pass duplicates (within 5 minutes).
   * **Rule 3 (Large polygons crossing grid lines):** If a polygon is too large for a single satellite grid, the tool automatically cuts it into non-overlapping parts so no water area is ever double-counted. It processes each part separately, then stitches matching same-product dates together within your join window (default 3 days)—always prioritizing the clearest (highest valid coverage) combination first, then the smallest time gap.

## Understanding Your Output Files

### 1. Main Time-Series Spreadsheet (`<input>_dswx.csv`)

Open this directly in Excel, Google Sheets, or QGIS. Every row is one date for one polygon (across all requested date ranges), containing all your original GeoJSON columns plus:

* `product` — `DSWx-HLS` or `DSWx-S1`
* `datetime_utc` — Satellite acquisition date and time (UTC)
* `time_diff_hours` — `0.0` for normal polygons; hours between stitched parts for split polygons
* `parts_joined` — `1` for normal polygons; number of stitched parts for split polygons
* `polygon_area_sqm` — Total geodesic area of your polygon ($\text{m}^2$)
* `clear_wsa_sqm` / `clear_wsa_pct` — Open Water (class `1`) area ($\text{m}^2$) and percentage of total polygon pixels (`0`–`100`)
* `all_wsa_sqm` / `all_wsa_pct` — Total detected water (`1+2` for HLS; `1+3` for S1) area ($\text{m}^2$) and percentage of total polygon pixels (`0`–`100`)
* `invalid_coverage_sqm` — Cloud/shadow/masked/NoData area ($\text{m}^2$)
* `invalid_coverage_pct` / `valid_coverage_pct` — Percentage of invalid vs. valid pixels (`0`–`100`)
* `tiles_used` & `granules_used` — Exact NASA satellite tile(s) and file ID(s) used
* `joined_parts_detail` — For split polygons, shows exactly which parts, dates, and `clear_wsa`/`all_wsa` values were stitched together
* `raster_files` — Relative file path(s) to the clipped GeoTIFF map(s) (when raster download is enabled)
* `skipped` & `skip_reason` — Tells you if a polygon had no data (`no_granules`), incomplete grid coverage (`incomplete_tile_coverage`), couldn't be stitched (`no_valid_join`), or had a read error (`read_error`)

### 2. HLS Temporal Mosaic Spreadsheet (`<output>_hls_mosaic.csv`)

Created automatically whenever `hls` is included. Contains one row per polygon per requested date range, with all your original GeoJSON columns plus:

* `date_range_start` / `date_range_end` — Start and end dates (`YYYY-MM-DD`) of the composited window
* `product` — `DSWx-HLS-Mosaic`
* `observations_used` — Number of deduplicated HLS passes composited in this date range
* `parts_total` / `parts_with_data` — Total polygon parts (`1` for normal polygons) and how many parts had HLS passes in this date range
* `polygon_area_sqm` — Total geodesic area of your polygon ($\text{m}^2$)
* `max_clear_wsa_sqm` / `max_clear_wsa_pct` — Post-mosaic maximum Open Water (`1`) area ($\text{m}^2$) and percentage of total polygon pixels
* `max_all_wsa_sqm` / `max_all_wsa_pct` — Post-mosaic maximum All Water (`1+2`) area ($\text{m}^2$) and percentage of total polygon pixels
* `invalid_coverage_sqm` / `invalid_coverage_pct` / `valid_coverage_pct` — Residual invalid vs. valid coverage after temporal compositing
* `tiles_used` & `granules_used` — All MGRS tiles and HLS granule IDs combined into the mosaic
* `mosaic_raster_files` — Relative path(s) to the saved mosaic GeoTIFF(s) (when raster download is enabled)
* `skipped` & `skip_reason` — Indicates `no_hls_granules`, `no_granules`, `incomplete_tile_coverage`, or `read_error` if no mosaic could be built

### 3. Split Polygon Spreadsheets (`<output>_splits/`)

Created automatically only if a polygon crosses multiple satellite grids:

* `<polygon>_part1.csv`, `<polygon>_part2.csv`, … — Individual per-pass results for each split piece (including `clear_wsa_sqm`/`pct`, `all_wsa_sqm`/`pct`, and exact pixel counts `total_pixels`, `valid_pixels`, `clear_water_pixels`, `all_water_pixels`).
* `<polygon>_joined.csv` — The stitched results for that polygon.

### 4. Clipped Water Maps & HLS Mosaic GeoTIFFs (`<output>_rasters/`, optional)

Created when you confirm the raster download prompt or pass `--download-rasters`. Saves lightweight GeoTIFF files clipped strictly to your polygon's shape, preserving NASA's original OPERA color palette so they render immediately in QGIS:

* **Per-pass clipped maps:**
  * `<output>_rasters/<polygon>/<granule_id>.tif` (single-grid / overlap polygons)
  * `<output>_rasters/<polygon>/<part_id>/<granule_id>.tif` (split polygons)
* **Per-date-range HLS temporal mosaic maps:**
  * `<output>_rasters/<polygon>/mosaics/<polygon>_hls_mosaic_<start>_to_<end>.tif`
  * `<output>_rasters/<polygon>/<part_id>/mosaics/<polygon>_<part_id>_hls_mosaic_<start>_to_<end>.tif` (split polygons)
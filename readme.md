# opera-dswx-geojson (`dswx`)

A simple command-line tool that measures **surface water area** and **cloud/invalid coverage** inside your polygons over time using **NASA OPERA** satellite data (**DSWx-HLS** and **DSWx-S1**).

You give it a **GeoJSON** file of your waterbodies (lakes, reservoirs, wetlands) and one or more date ranges. It streams only the small area covering your polygons from NASA's cloud—without downloading huge satellite images—and saves clean **CSV** spreadsheets you can open directly in Excel, QGIS, or any data tool.

## Quick Start (3 Steps)

1. **Create a free NASA Earthdata account** (one-time setup):
   Sign up at <https://urs.earthdata.nasa.gov/users/new>.

2. **Install the tool** using the Windows or Linux steps below (no Git or Python installation needed).

3. **Run the tool**:
   The very first time you run `dswx`, it will ask for your NASA Earthdata username and password and **save them automatically** so you won't have to type them again.

## Installation

You do **not** need to install Python or Git beforehand. We use a lightweight helper called `uv` that sets everything up automatically (using Python 3.12 for best compatibility).

> **Note:** Replace `<your-username>` in the commands below with the GitHub username hosting this tool.

### Windows

1. **Open PowerShell** (click the Start menu, type **PowerShell**, and open it).

2. **Install `uv`** by pasting this line and pressing Enter:

   ```powershell
   powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
   ```

   *(If your work computer blocks PowerShell scripts, run this instead: `winget install --id=astral-sh.uv -e`)*

3. **Close and reopen PowerShell**, then install the tool:

   ```powershell
   uv tool install --python 3.12 https://github.com/<your-username>/opera-dswx-geojson/archive/refs/heads/main.zip
   ```

4. **Check that it works:**

   ```powershell
   dswx --help
   ```

   *(If PowerShell says the command is not recognized, run `uv tool update-shell`, close PowerShell, open a new window, and try again.)*

### Linux

1. **Open your Terminal** and install `uv`:

   ```bash
   curl -LsSf https://astral.sh/uv/install.sh | sh
   ```

   *(If `curl` is not installed, use: `wget -qO- https://astral.sh/uv/install.sh | sh`)*

2. **Close and reopen your Terminal**, then install the tool:

   ```bash
   uv tool install --python 3.12 https://github.com/<your-username>/opera-dswx-geojson/archive/refs/heads/main.zip
   ```

3. **Check that it works:**

   ```bash
   dswx --help
   ```

   *(If your terminal says the command is not found, run `uv tool update-shell`, reopen your terminal, and try again.)*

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

* If your polygons have a `name` column (and any other columns like `district` or `id`), the tool automatically keeps all of them in your output CSV.

## How to Run

### Easiest Way (Guided Prompts)

Simply type:

```bash
dswx
```

The tool will ask you step-by-step for your input GeoJSON file path and one or more date ranges (`YYYY-MM-DD`).

### Running With Options in One Command

```bash
# Single date window: uses both HLS and Sentinel-1, saves lakes_dswx.csv
dswx -i lakes.geojson --date-range 2026-05-01 2026-05-31

# Multiple date windows in one command (e.g., year-on-year comparison)
dswx -i lakes.geojson --date-range 2025-05-01 2025-05-31 --date-range 2026-05-01 2026-05-31

# Custom output path, HLS only, 2-day join window, and save clipped GeoTIFF maps
dswx -i reservoirs.geojson -o results/reservoirs.csv --date-range 2026-05-01 2026-06-30 --source hls --join-tolerance-days 2 --download-rasters
```

### Available Options

| Option | Default | What it does |
| ----- | ----- | ----- |
| `-i`, `--input` | *(asks you)* | Path to your input GeoJSON file. |
| `-o`, `--output` | `<input>_dswx.csv` | Where to save the output CSV spreadsheet. |
| `--date-range START END` | *(asks you)* | Date window in `YYYY-MM-DD YYYY-MM-DD` format. Repeat to query multiple separate windows in one run (results are combined into the same output files). |
| `--source` | `hls` and `s1` | Choose `hls` (optical: Sentinel-2 & Landsat) and/or `s1` (radar: Sentinel-1). |
| `--dedup-tolerance-minutes` | `5` | Time window (minutes) used to avoid duplicate passes from the same satellite overpass. |
| `--join-tolerance-days` | `3` | Max days allowed between parts when stitching a polygon that crosses satellite grid lines. |
| `--download-rasters` | Off | Also save small GeoTIFF water maps clipped strictly to your polygon area (for viewing in QGIS). |
| `--raster-dir` | `<output>_rasters/` | Custom folder for the clipped GeoTIFF maps (used with `--download-rasters`). |
| `--help` | — | Displays full help and examples right in your terminal. |

## What Happens Behind the Scenes

1. **No giant downloads:** Instead of downloading full 109 km × 109 km satellite tiles, the tool reads only the exact pixels inside your polygon directly from NASA's cloud.

2. **Water vs. Invalid Pixels (30 m resolution):**

   * **DSWx-HLS (Optical — Sentinel-2 & Landsat 8/9):** Counts *Open Water* (`1`) and *Partial Surface Water* (`2`) as water. Clouds, shadows, snow/ice, ocean mask, and NoData (`252–255`) are counted as invalid.

   * **DSWx-S1 (Radar — Sentinel-1):** Counts *Open Water* (`1`) and *Inundated Vegetation* (`3`) as water. HAND mask, terrain/radar shadows, ocean mask, and NoData (`250, 251, 254, 255`) are counted as invalid.

3. **Smart Deduplication & Tile Handling:**

   * **Rule 1 (Latest version wins):** If NASA reprocessed the same satellite pass, only the newest version is kept.

   * **Rule 2 (Tile overlap bonus):** If a polygon sits inside the ~9.8 km overlap between two neighboring satellite grids, the tool uses passes from **all** covering grids to give you more observation dates—while automatically removing same-pass duplicates (within 5 minutes).

   * **Rule 3 (Large polygons crossing grid lines):** If a polygon is too large for a single satellite grid, the tool automatically cuts it into non-overlapping parts so no water area is ever double-counted. It processes each part separately, then stitches matching same-product dates together within your join window (default 3 days)—always prioritizing the clearest (highest valid coverage) combination first, then the smallest time gap.

## Understanding Your Output Files

### 1. Main Spreadsheet (`<input>_dswx.csv`)

Open this directly in Excel, Google Sheets, or QGIS. Every row is one date for one polygon (across all requested date ranges), containing all your original GeoJSON columns plus:

* `product` — `DSWx-HLS` or `DSWx-S1`

* `datetime_utc` — Satellite acquisition date and time (UTC)

* `time_diff_hours` — `0.0` for normal polygons; hours between stitched parts for split polygons

* `parts_joined` — `1` for normal polygons; number of stitched parts for split polygons

* `polygon_area_sqm` — Total area of your polygon ($\text{m}^2$)

* `water_spread_area_sqm` — Detected water area ($\text{m}^2$)

* `invalid_coverage_sqm` — Cloud/shadow/masked/NoData area ($\text{m}^2$)

* `valid_coverage_pct` / `invalid_coverage_pct` — Percentage of clear vs. invalid pixels (`0`–`100`)

* `tiles_used` & `granules_used` — Exact NASA satellite tile(s) and file ID(s) used

* `joined_parts_detail` — For split polygons, shows exactly which parts and dates were stitched together

* `raster_files` — File path to the clipped GeoTIFF map (if `--download-rasters` was used)

* `skipped` & `skip_reason` — Tells you if a polygon had no data (`no_granules`), incomplete grid coverage (`incomplete_tile_coverage`), couldn't be stitched (`no_valid_join`), or had a read error (`read_error`)

### 2. Split Polygon Spreadsheets (`<output>_splits/`)

Created automatically only if a polygon crosses multiple satellite grids:

* `<polygon>_part1.csv`, `<polygon>_part2.csv`, … — Individual results for each split piece.

* `<polygon>_joined.csv` — The stitched results for that polygon.

### 3. Clipped Water Maps (`<output>_rasters/`, optional)

Created only if you add `--download-rasters`. Saves lightweight GeoTIFF files clipped strictly to your polygon's shape (with NASA's original water color palette preserved so they look great immediately in QGIS).
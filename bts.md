# Technical Methodology and Reference Guide (`bts.md`)

This document describes the NASA OPERA Dynamic Surface Water Extent (DSWx) satellite products, pixel classification schemes, MGRS tiling and granule nomenclature, and the end-to-end processing methodology implemented by the `dswx` command-line application.

---

## 1. NASA OPERA Dynamic Surface Water Extent (DSWx) Products

The **OPERA** (*Observational Products for End-Users from Remote Sensing Analysis*) project produces analysis-ready, 30-meter spatial resolution surface water maps on a standardized UTM grid. Each pixel represents $30\text{ m} \times 30\text{ m} = 900\text{ m}^2$ ($0.09\text{ ha}$).

The `dswx` utility integrates two complementary OPERA Level-3 products:

| Attribute | **DSWx-HLS** (`OPERA_L3_DSWX-HLS_V1`) | **DSWx-S1** (`OPERA_L3_DSWX-S1_V1`) |
| :--- | :--- | :--- |
| **Observation Type** | Optical multispectral reflectance | C-band Synthetic Aperture Radar (SAR) backscatter |
| **Constellation** | Harmonized Landsat 8/9 (NASA/USGS) and Sentinel-2A/2B (ESA) | Sentinel-1A/1C (ESA) |
| **All-Weather / Cloud Penetration** | No; obstructed by clouds, cloud shadows, and snow/ice | Yes; penetrates cloud cover and operates independent of solar illumination |
| **Secondary Water Class** | **Partial Surface Water (`2`)** — mixed water/non-water pixels along shorelines, shallow fringes, or narrow channels | **Inundated Vegetation (`3`)** — standing water beneath vegetation canopies (flooded crops, wetlands, emergent macrophytes) |
| **Primary Operational Strengths** | High boundary precision, frequent revisit intervals (typically 2–5 days combined), and clear delineation of open water and shallow margins | Continuous monitoring during monsoon and flood conditions; detection of sub-canopy inundation |
| **Primary Operational Constraints** | Optical obscuration during cloud cover; inability to detect water beneath dense canopy | Topographic masking in steep terrain (HAND mask and radar layover/shadow); wind-roughened water surfaces or smooth dry terrain can introduce backscatter ambiguity |

Using both collections in tandem provides high-frequency optical mapping during clear periods and uninterrupted radar coverage during cloud-dominated monsoon periods.

---

## 2. Classification Scheme (`B01_WTR` Layer) and Area Metrics

Each OPERA DSWx granule consists of multiple geospatial bands (water classification, diagnostic tests, confidence layers, and masks). The `dswx` application reads the primary water classification band, **`B01_WTR`**, in which every 30 m pixel is assigned an integer class code.

### 2.1 Valid Surface Classes

* **`0` — Not Water** *(DSWx-HLS and DSWx-S1)*
  Unobstructed land surface with no detected surface water (dry soil, exposed bed, rock, built-up surfaces, or unflooded vegetation).
* **`1` — Open Water** *(DSWx-HLS and DSWx-S1)*
  Unobstructed standing or flowing surface water occupying the pixel. In optical imagery (HLS), open water exhibits strong absorption in near-infrared and shortwave-infrared wavelengths. In radar imagery (S1), smooth open water produces specular reflection away from the sensor, resulting in low backscatter.
* **`2` — Partial Surface Water** *(DSWx-HLS only)*
  Mixed pixels containing both surface water and dry land or emergent features within the $30\text{ m} \times 30\text{ m}$ footprint. This class typically occurs along reservoir shorelines, receding margins, shallow mudflats, narrow canals, and areas with scattered floating vegetation.
* **`3` — Inundated Vegetation** *(DSWx-S1 only)*
  Standing water beneath emergent or woody vegetation, such as flooded agricultural fields, marshes, reeds, or submerged shoreline shrubs. Microwave signals penetrate the canopy and undergo a double-bounce reflection between the flat water surface and vertical plant stems, distinguishing flooded vegetation from dry vegetation and open water.

### 2.2 Invalid and Masked Classes

Pixels where surface water cannot be reliably determined are assigned mask values between `250` and `255`. These pixels are excluded from water counts and tracked explicitly under invalid coverage metrics.

| Code | Product | Class Name | Description |
| :---: | :---: | :--- | :--- |
| **`250`** | DSWx-S1 | **HAND Mask** | *Height Above Nearest Drainage* mask. Excludes upland terrain and steep slopes well above local drainage networks to prevent terrain-induced false positives. |
| **`251`** | DSWx-S1 | **Radar Layover / Shadow** | Areas affected by side-looking SAR geometric distortion or terrain blockage along steep hills and embankments. |
| **`252`** | DSWx-HLS | **Snow / Ice** | Pixels obscured by snow or ice cover. |
| **`253`** | DSWx-HLS | **Cloud / Cloud Shadow** | Pixels obscured by clouds or cast cloud shadows at acquisition time. |
| **`254`** | Both | **Ocean Mask** | Pixels falling within the open-ocean mask outside inland surface-water domains. |
| **`255`** | Both | **Fill Value / NoData** | Unobserved pixels outside the active satellite swath or outside the clipped polygon mask. |

### 2.3 Water Spread Area (WSA) Definitions

For every observation, `dswx` computes two distinct water spread metrics in both square meters (`*_sqm`) and percentage of total polygon pixels (`*_pct`):

| Metric | DSWx-HLS Classes | DSWx-S1 Classes | Analytical Purpose |
| :--- | :--- | :--- | :--- |
| **`clear_wsa`** (`clear_wsa_sqm`, `clear_wsa_pct`) | `1` *(Open Water)* | `1` *(Open Water)* | Conservative estimate restricted strictly to open water; directly comparable across HLS and S1. |
| **`all_wsa`** (`all_wsa_sqm`, `all_wsa_pct`) | `1`, `2` *(Open + Partial Water)* | `1`, `3` *(Open Water + Inundated Vegetation)* | Comprehensive estimate incorporating shallow/mixed shorelines (HLS) or flooded vegetation (S1). |

### 2.4 Percentage Normalization

All coverage percentages—`clear_wsa_pct`, `all_wsa_pct`, `valid_coverage_pct`, and `invalid_coverage_pct`—are normalized against the **total number of pixels inside the polygon**:

$$\text{clear\_wsa\_pct} = \frac{N_{\text{clear\_water}}}{N_{\text{total}}} \times 100, \qquad \text{all\_wsa\_pct} = \frac{N_{\text{all\_water}}}{N_{\text{total}}} \times 100$$

$$\text{valid\_coverage\_pct} = \frac{N_{\text{valid}}}{N_{\text{total}}} \times 100, \qquad \text{invalid\_coverage\_pct} = \frac{N_{\text{invalid}}}{N_{\text{total}}} \times 100$$

This denominator ensures strict monotonicity on every observation:

$$\text{clear\_wsa\_pct} \le \text{all\_wsa\_pct} \le \text{valid\_coverage\_pct} \le 100\%$$

Normalizing against total polygon pixels rather than valid pixels prevents artificially inflated water percentages during partially clouded passes (for example, when clouds conceal the dry perimeter while leaving only the central pool visible).

---

## 3. MGRS Tiling System and Granule Nomenclature

### 3.1 MGRS Spatial Grid

NASA OPERA DSWx products are distributed on the **Military Grid Reference System (MGRS)** tile grid, derived from the Sentinel-2 tiling scheme and projected into local **UTM (Universal Transverse Mercator)** coordinate reference systems:

* **Tile Dimensions:** Each MGRS tile covers **$109.8\text{ km} \times 109.8\text{ km}$** ($3{,}660 \times 3{,}660$ pixels at 30 m resolution).
* **Inter-Tile Overlap:** Adjacent MGRS tiles overlap by approximately **$9.8\text{ km}$** along shared borders to guarantee seamless spatial continuity across grid and UTM zone transitions.
* **Spatial Implications for Waterbody Polygons:**
  1. **Single-tile polygon:** Contained entirely within one MGRS tile.
  2. **Overlap-zone polygon:** Contained entirely within the overlap strip shared by two or more adjacent MGRS tiles. Because adjacent satellite orbital tracks frequently illuminate neighboring tiles on different dates, retaining all covering tiles increases temporal sampling density.
  3. **Multi-tile (border-crossing) polygon:** Extends beyond the boundary of any single MGRS tile and must be partitioned into disjoint parts to avoid double-counting water area in the overlap zone.

### 3.2 Granule Definition and Filename Structure

A **granule** is an individual OPERA data package representing a single satellite acquisition over a single MGRS tile. Every granule identifier and GeoTIFF filename follows a standardized, underscore-delimited convention:

```text
DSWx-HLS:  OPERA_L3_DSWx-HLS_T44QKE_20260501T051200Z_20260503T112015Z_S2A_30_v1.0_B01_WTR.tif
DSWx-S1:   OPERA_L3_DSWx-S1_T44QKE_20260510T123045Z_20260511T041522Z_S1A_30_v1.0_B01_WTR.tif
```

| Position | Field | Example | Specification |
| :---: | :--- | :--- | :--- |
| 1 | Project | `OPERA` | NASA OPERA surface observation program. |
| 2 | Processing Level | `L3` | Level-3 gridded, analysis-ready geophysical product. |
| 3 | Product Identifier | `DSWx-HLS` / `DSWx-S1` | Optical (HLS) or radar (S1) Dynamic Surface Water Extent. |
| 4 | MGRS Tile ID | `T44QKE` | `T` prefix + UTM zone number (`44`) + latitude band (`Q`) + 100 km grid square (`KE`). |
| 5 | Acquisition Timestamp | `20260501T051200Z` | Date and time of satellite overpass in UTC (`YYYYMMDDTHHMMSSZ`). |
| 6 | Production Timestamp | `20260503T112015Z` | Date and time the granule was generated or reprocessed by NASA in UTC. |
| 7 | Sensor | `S2A`, `S2B`, `L8`, `L9`, `S1A` | Source platform (Sentinel-2A/2B, Landsat 8/9, or Sentinel-1A). |
| 8 | Pixel Spacing | `30` | Ground sample distance in meters (30 m). |
| 9 | Product Version | `v1.0` | OPERA algorithm and format version. |
| 10 | Asset Layer *(GeoTIFF)* | `B01_WTR.tif` | Band 01 primary water classification raster. |

All timestamps in granule identifiers and output CSV columns are recorded in **UTC (`Z`)**. To obtain Indian Standard Time (IST), add **+05:30** to the UTC timestamp (e.g., `05:12:00Z` corresponds to `10:42:00 IST`).

---

## 4. End-to-End Processing Methodology (`dswx`)

The `dswx` application executes a deterministic 10-stage pipeline for every GeoJSON FeatureCollection provided.

### Stage 1: Parameter Configuration and NASA Earthdata Authentication
1. The CLI resolves the input GeoJSON path, output CSV path (default `<input>_dswx.csv`), satellite sources (`hls` and/or `s1`), and one or more `(start, end)` date ranges. When optional parameters are omitted, interactive prompts collect them—including whether to export polygon-clipped GeoTIFF rasters. Passing `--download-rasters` or `--no-download-rasters` explicitly disables the raster prompt for automated execution.
2. Credentials are authenticated against **NASA Earthdata Login** (`urs.earthdata.nasa.gov`) and persisted locally so subsequent runs do not require re-entry.

### Stage 2: Geometry Validation, Attribute Preservation, and Geodesic Area
For each polygon feature in the input GeoJSON:
1. The geometry is verified to be a `Polygon` or `MultiPolygon`, stripped of any third (Z) dimension, and repaired automatically if minor topological invalidity is present.
2. All original GeoJSON feature properties (e.g., `name`, `district`, `id`) are retained in their original order and propagated to every output CSV.
3. The true surface area (`polygon_area_sqm`) is calculated directly on the **WGS84 ellipsoid** using geodesic geometry routines, providing an undistorted reference area independent of UTM projection scale factors.

### Stage 3: Catalog Search via NASA CMR
Using the WGS84 bounding box of each polygon and all specified date ranges, `dswx` queries NASA's **Common Metadata Repository (CMR)** for matching `OPERA_L3_DSWX-HLS_V1` and/or `OPERA_L3_DSWX-S1_V1` granules. Only lightweight metadata (granule IDs, acquisition and production timestamps, and `_B01_WTR.tif` URLs) are retrieved at this stage. Duplicate catalog hits across overlapping date ranges are removed prior to raster access.

### Stage 4: MGRS Tile Coverage Classification
To determine how a polygon relates to the available satellite grid without downloading full rasters, `dswx` reads only the GeoTIFF header of one representative granule per MGRS tile to extract its exact UTM CRS and bounding box. Each polygon is projected into each tile's CRS and classified into one of three regimes:

* **Single-Tile Coverage:** One MGRS tile completely contains the polygon.
* **Overlap-Zone Coverage:** Two or more MGRS tiles completely contain the polygon. All covering tiles are retained and ranked by proximity of the tile centroid to the polygon centroid, maximizing temporal coverage across adjacent satellite tracks.
* **Multi-Tile (Border-Crossing) Coverage:** No single MGRS tile contains the polygon; the polygon proceeds to Stage 5.

### Stage 5: MECE Partitioning for Multi-Tile Polygons
When a waterbody spans multiple MGRS tiles, naively summing pixel counts across tiles would double-count the ~9.8 km overlap zone. To eliminate double-counting, `dswx` partitions the polygon into **Mutually Exclusive, Collectively Exhaustive (MECE)** disjoint sub-polygons:

1. Among available tiles, the tile covering the largest geodesic area of the remaining polygon is selected, and its intersection is extracted as `part1`.
2. That area is subtracted from the remaining geometry, and the procedure repeats iteratively (`part2`, `part3`, …) until the entire polygon is covered.
3. Geometric slivers smaller than one 30 m pixel ($900\text{ m}^2$) are discarded.
4. **Completeness Guard:** If the available tiles in the requested date window(s) still leave an uncovered area $\ge 900\text{ m}^2$, the polygon is not partially summed; it is recorded with `skipped = true` and `skip_reason = incomplete_tile_coverage`.

Each disjoint part is processed independently through Stages 6–8, written to an individual CSV under `<output>_splits/`, and recombined in Stage 9.

### Stage 6: Two-Stage Pass Deduplication
Duplicate passes within `--dedup-tolerance-minutes` (default **5 minutes**) are resolved in two stages:

* **Stage A — Reprocessed Granule Filtering (Pre-Read):** Granules sharing the same `(product, MGRS tile, sensor)` within the tolerance window are clustered, and only the granule with the **latest OPERA production timestamp** is retained. Superseded versions are discarded before any pixel data are transferred.
* **Stage B — Cross-Tile and Cross-Sensor Resolution:**
  * *Same sensor across overlapping tiles:* Covering tiles are evaluated in order of closest tile centroid. If the primary covering tile contains zero swath-edge Fill/NoData (`255`) pixels inside the polygon, alternate covering tiles are not streamed. If swath-edge NoData or a read error occurs, alternate covering tiles are evaluated and the observation with the lowest `invalid_coverage_pct` (and fewest fill pixels) is selected.
  * *Distinct sensors within the tolerance window (e.g., Landsat and Sentinel-2):* Both sensors are evaluated, and the observation with the **highest valid coverage (lowest `invalid_coverage_pct`)** is selected, breaking ties by latest production timestamp and closest tile center.

### Stage 7: Windowed COG Streaming and Pixel Accounting
OPERA `_B01_WTR.tif` files are hosted as **Cloud-Optimized GeoTIFFs (COGs)**, enabling HTTP byte-range reads of arbitrary subsets without downloading full 109.8 km tiles.

For each selected granule:
1. The polygon is reprojected into the granule's UTM CRS, and the minimal pixel window enclosing the polygon bounding box is streamed directly over HTTPS.
2. A polygon raster mask identifies pixels whose centers fall within the polygon boundary (`all_touched=False`). For narrow or sub-pixel geometries that do not contain any 30 m pixel center, the mask automatically falls back to `all_touched=True` to avoid empty counts.
3. Pixel counts are tallied for `clear_water`, `all_water`, `valid`, `invalid`, and `total` pixels, multiplying by the exact tile pixel area ($|a \times e|$, typically $900\text{ m}^2$) to yield `clear_wsa_sqm`, `clear_wsa_pct`, `all_wsa_sqm`, `all_wsa_pct`, `invalid_coverage_sqm`, `invalid_coverage_pct`, and `valid_coverage_pct`.
4. If raster export is enabled, the polygon-masked array is written as a DEFLATE-compressed GeoTIFF retaining its native UTM CRS, geotransform, NoData value, and original OPERA color table.

### Stage 8: Per-Date-Range HLS Temporal Compositing (Max-Water Mosaic)
Whenever `hls` is enabled, `dswx` constructs a pixel-level **temporal mosaic** for each requested date range during the existing streaming pass (requiring zero additional network requests).

All deduplicated HLS observations whose UTC acquisition timestamp falls within `[date_range_start 00:00:00Z, date_range_end 23:59:59Z]` are composited pixel-by-pixel using a strict **max-water priority hierarchy**:

| Priority | `B01_WTR` Code | Class | Resulting Mosaic Interpretation |
| :---: | :---: | :--- | :--- |
| **1 (Highest)** | `1` | Open Water | Contributes to `max_clear_wsa`, `max_all_wsa`, and `valid` |
| **2** | `2` | Partial Surface Water | Contributes to `max_all_wsa` and `valid` |
| **3** | `0` | Not Water | Contributes to `valid` only |
| **4** | `252`, `253`, `254` | Snow/Ice, Cloud/Shadow, Ocean | Remains `invalid` only if never valid on any pass in the window |
| **5 (Lowest)** | `255` | Fill / NoData | Remains `invalid` only if unobserved across all passes in the window |

**Multi-Tile and Split-Polygon Handling in Mosaics:**
* **Overlap-zone polygons:** The mosaic grid is anchored to the first contributing HLS observation's CRS and transform. Subsequent observations from alternate overlapping tiles with different grids or UTM zones are reprojected onto the anchor grid using **nearest-neighbor resampling** (`Resampling.nearest`) to preserve discrete class integers prior to priority comparison.
* **Split multi-tile polygons:** Each disjoint MECE part is composited independently across each date range. Whole-polygon mosaic metrics are then aggregated by summing `max_clear_wsa_sqm`, `max_all_wsa_sqm`, `invalid_coverage_sqm`, and pixel-weighted areas across all parts. If a split part receives zero HLS observations in a specific date range, that part's geodesic area is added to total and invalid area so unobserved portions are accurately reflected in `invalid_coverage_pct` and `parts_with_data`.
* **Mosaic GeoTIFF Export:** When raster export is enabled, each per-date-range mosaic is saved as a color-mapped GeoTIFF under `<output>_rasters/<polygon>/mosaics/` (or `<output>_rasters/<polygon>/<part_id>/mosaics/` for split polygons).

### Stage 9: Temporal Joining of Split Polygon Parts (Per-Pass Time Series)
Because neighboring MGRS tiles are frequently acquired on different days, split polygon parts are reassembled into whole-polygon per-pass observations as follows:

1. **Product Separation:** Parts are matched strictly within the same product (`DSWx-HLS` with `DSWx-HLS`; `DSWx-S1` with `DSWx-S1`).
2. **Validity Pre-Filter:** Part observations with read errors or `0` valid pixels (100% obscured/NoData) are excluded prior to matching.
3. **Time-Window Enumeration:** All $k$-part combinations whose total temporal spread ($\max(t_i) - \min(t_i)$) is within `--join-tolerance-days` (default **3 days**) are enumerated using sliding-window binary search.
4. **Optimization Criterion:** Candidate combinations are ranked by **highest combined valid coverage (`valid_coverage_pct`) first**, and **smallest temporal spread (`time_diff_hours`) second**.
5. **One-to-One Assignment:** Combinations are locked greedily so no individual part observation is reused across multiple joined records.
6. **Aggregation and Provenance:** `clear_wsa_sqm`, `all_wsa_sqm`, and `invalid_coverage_sqm` are summed across joined parts; percentages are computed as pixel-area-weighted ratios across all parts; and complete per-part provenance (tile, UTC timestamp, granule ID, `clear_wsa_sqm`, `all_wsa_sqm`, and valid coverage) is recorded in `joined_parts_detail`.

### Stage 10: Terminal Reporting and Output File Generation
* **Terminal Display:** Progress lines report percentages only (`valid`, `clear_wsa`, `all_wsa` for individual/joined passes; `valid`, `invalid`, `max_clear_wsa`, `max_all_wsa` for HLS mosaics), followed by a summary table of polygon counts, emitted rows, and saved rasters.
* **Output Artifacts:**
  1. **Main Time-Series CSV** (`<input>_dswx.csv` or `-o <path>`): Per-pass observations across all polygons and date ranges with full area (`*_sqm`) and percentage (`*_pct`) columns.
  2. **HLS Temporal Mosaic CSV** (`<output>_hls_mosaic.csv`): Automatically generated whenever `hls` is included; one row per polygon per date range.
  3. **Split Polygon CSVs** (`<output>_splits/`): Generated only for multi-tile polygons (`<polygon>_part1.csv`, …, and `<polygon>_joined.csv`).
  4. **Clipped GeoTIFF Rasters** (`<output>_rasters/`, optional): Per-pass clipped rasters and per-date-range HLS mosaic rasters ready for direct GIS inspection.

---

## 5. Status Flags (`skip_reason`) and Analytical Guidance

### 5.1 Standardized `skip_reason` Codes

No polygon or date range is omitted silently. When valid measurements cannot be produced, a row is written with `skipped = true` and a standardized diagnostic code:

| `skip_reason` | Cause | Recommended Action |
| :--- | :--- | :--- |
| `no_granules` | No matching OPERA granules exist in NASA CMR for the polygon and requested date range(s). | Expand the date range or verify that the input GeoJSON uses WGS84 (`EPSG:4326`) coordinates. |
| `no_hls_granules` | *(HLS Mosaic CSV only)* No HLS passes occurred within the specific date range, though other products or windows may have returned data. | Extend the date window if an optical composite is required for that period. |
| `incomplete_tile_coverage` | A multi-tile polygon had granules covering only a subset of its intersecting MGRS tiles, leaving $\ge 900\text{ m}^2$ uncovered. | Extend the date range so all intersecting MGRS tiles are observed. |
| `no_valid_join` | A split polygon had per-part observations, but no complete set of valid (non-100%-invalid) part observations fell within `--join-tolerance-days`. | Increase `--join-tolerance-days` or inspect individual part CSVs under `<output>_splits/`. |
| `read_error` | Remote COG header or window reads failed after HTTP retries. | Verify network connectivity and Earthdata Login credentials, then re-run. |

### 5.2 Interpretation Notes

* **Evaluate `valid_coverage_pct` alongside single-date WSA:** Sharp single-date drops in optical `clear_wsa_pct` frequently reflect transient cloud cover (`valid_coverage_pct < 100%`) rather than hydrological drawdown.
* **Use `<output>_hls_mosaic.csv` for cloud-affected periods:** Temporal compositing across multiple passes within a window suppresses intermittent cloud cover and reports the residual `invalid_coverage_pct` alongside maximum observed `max_clear_wsa` and `max_all_wsa`.
* **Interpret the `all_wsa` − `clear_wsa` differential:** In DSWx-HLS, a wide differential indicates substantial shallow/receding shoreline fringes or narrow inflow channels (`Partial Surface Water`). In DSWx-S1, a wide differential indicates standing water beneath emergent vegetation or flooded perimeter crops (`Inundated Vegetation`).
* **Cross-sensor consistency:** During cloud-free windows with high `valid_coverage_pct`, `clear_wsa` (Class `1`) provides the most consistent baseline for comparing DSWx-HLS and DSWx-S1 time series.

# Technical Methodology and Reference Guide (`bts.md`)

This document describes the NASA OPERA Dynamic Surface Water Extent (DSWx) satellite products, official `B01_WTR` classification schemes, MGRS tiling and granule nomenclature, and the end-to-end processing methodology implemented by the `dswx` command-line application.

---

## 1. NASA OPERA Dynamic Surface Water Extent (DSWx) Products

The **OPERA** (*Observational Products for End-Users from Remote Sensing Analysis*) project—managed by NASA's Jet Propulsion Laboratory (JPL) in response to U.S. Satellite Needs Working Group (SNWG) requirements—produces analysis-ready, Level-3 surface water extent products archived and distributed by NASA's **Physical Oceanography Distributed Active Archive Center (PO.DAAC)**.

Both products integrated by `dswx` share a uniform **30-meter spatial resolution** ($30\text{ m} \times 30\text{ m} = 900\text{ m}^2 = 0.09\text{ ha}$ per pixel), near-global land coverage excluding Antarctica ($84^\circ\text{N}$ to $84^\circ\text{S}$), Cloud-Optimized GeoTIFF (**COG**) formatting, and an identical **MGRS/UTM** tiling grid.

| Specification | **DSWx-HLS** (`OPERA_L3_DSWX-HLS_V1`) | **DSWx-S1** (`OPERA_L3_DSWX-S1_V1`) |
| :--- | :--- | :--- |
| **DOI** | `10.5067/OPDSW-PL3V1` | `10.5067/OPDSWS1-L3V1` |
| **Input Dataset** | Harmonized Landsat and Sentinel-2 (HLS v2.0) surface reflectance | OPERA Radiometric Terrain Corrected SAR Backscatter (`OPERA_L2_RTC-S1_V1`, C-band SAR) |
| **Satellite Platforms** | Landsat 8 & 9 (OLI) and Sentinel-2A, 2B, & 2C (MSI) | Sentinel-1A (legacy), Sentinel-1C, & Sentinel-1D (C-SAR) |
| **Observation Type** | Optical multispectral reflectance | Synthetic Aperture Radar (SAR) backscatter |
| **Nominal Revisit** | Approximately 3 days (combined constellation) | 12 days nominal; 6 days in select areas and with dual-satellite Sentinel-1C/1D operations |
| **Production Latency** | < 24 hours after input HLS availability (typically 1–2 days post-acquisition) | < 24 hours after input RTC-S1 creation (typically 1–2 days post-acquisition) |
| **Catalog Temporal Extent** | `2016-01-01` to Present (validated forward production began April 2023) | `2023-12-01` to Present (validated forward production began September 2024) |
| **Cloud / Solar Dependency** | Obstructed by clouds, cloud shadows, and snow/ice; daylight-dependent | All-weather; penetrates cloud cover and operates independent of solar illumination |
| **Secondary Water Class** | **Partial Surface Water (`2`)** — mixed water/non-water pixels along shorelines, shallow fringes, or narrow channels | **Inundated Vegetation (`3`)** — standing water beneath emergent or woody vegetation canopies |
| **Key Product Layers** | 10 COG layers (`B01`–`B10`), including `B01_WTR` (water), binary water, confidence, diagnostic, cloud/shadow, terrain shadow, land cover, and DEM | Multi-band COG set including `B01_WTR` (water), `B02_BWTR` (binary water), `B03_CONF` (confidence), and `B04_DIAG` (diagnostic) |
| **Operational Constraints** | Cloud/shadow obscuration; inherited HLS Fmask caveats (see Section 2.2); cannot observe water beneath dense closed canopies | Designed for open inland waterbodies $>3\text{ ha}$ and $>200\text{ m}$ wide; topographic masking in steep terrain (HAND and layover/shadow masks) |

---

## 2. Classification Scheme (`B01_WTR` Layer) and Water Spread Area Metrics

The `dswx` utility reads only the primary water classification band, **`B01_WTR`** (`UInt8`), in which each 30 m pixel carries a discrete integer class value.

### 2.1 Valid Surface Classes

* **`0` — Not Water** *(DSWx-HLS and DSWx-S1)*
  Valid, unobstructed land surface not classified as water or masked. In DSWx-S1, land-cover masking can also assign pixels to class `0`.
* **`1` — Open Water** *(DSWx-HLS and DSWx-S1)*
  Pixel composed entirely of unobstructed standing or flowing surface water.
  * In **DSWx-HLS**, open water is identified from optical reflectance tests on cloud-free pixels.
  * In **DSWx-S1**, smooth open water reflects side-looking C-band radar energy away from the sensor (specular reflection), yielding low backscatter.
* **`2` — Partial Surface Water** *(DSWx-HLS only)*
  Mixed pixel containing partial surface water inundation (defined in the USGS DSWE / OPERA DSWx-HLS framework as $>20\%$ and $<100\%$ open water within the $30\text{ m} \times 30\text{ m}$ pixel), commonly observed along shorelines, shallow receding margins, narrow canals, and mixed aquatic-vegetation edges.
* **`3` — Inundated Vegetation** *(DSWx-S1 only)*
  Standing water beneath vegetation canopies—such as flooded cropland, wetlands, reeds, or submerged perimeter vegetation—detected via radar penetration and double-bounce backscatter between the water surface and vertical plant structure.

### 2.2 Invalid and Masked Classes

Pixels where reliable water classification is prevented are assigned codes in the `250`–`255` range and are tracked separately under invalid coverage:

| Code | Product | Official Class Name | Specification and Documented Caveats |
| :---: | :---: | :--- | :--- |
| **`250`** | DSWx-S1 | **Height Above Nearest Drainage (HAND) Masked** | Areas whose topographic elevation above the nearest drainage channel exceeds the HAND threshold, masking upland terrain where water pooling is hydrologically implausible. |
| **`251`** | DSWx-S1 | **Layover / Shadow Masked** | Areas affected by side-looking SAR geometric distortion (layover) or terrain blockage (shadow), copied directly from the input burst `RTC-S1` product. |
| **`252`** | DSWx-HLS | **Snow / Ice** | Inherited directly from the input HLS `Fmask` QA layer. *PO.DAAC documented caveat:* `Fmask` occasionally misclassifies water with high sediment loads, dissolved solids, or breaking waves as snow/ice. |
| **`253`** | DSWx-HLS | **Cloud / Cloud Shadow** | Cloud, cloud shadow, or adjacent-to-cloud/shadow pixels inherited from the input HLS `Fmask` QA layer. *PO.DAAC documented caveat:* cloud dilation and cirrus flags can obscure valid water, whereas unmasked clouds over water may be classified as Not Water (`0`). |
| **`254`** | DSWx-HLS | **Ocean Masked** | Pixels within the coastal/open-ocean mask outside the inland surface-water domain. *(Not part of the DSWx-S1 V1 `B01_WTR` class table.)* |
| **`255`** | Both | **Fill Value / NoData** | Unobserved pixels outside the active satellite swath or outside the polygon clip mask. |

### 2.3 Water Spread Area (WSA) Metric Definitions

For every observation, `dswx` reports two separate Water Spread Area metrics in both square meters (`*_sqm`) and percentage of total polygon pixels (`*_pct`):

| Output Metric | DSWx-HLS `B01_WTR` Classes | DSWx-S1 `B01_WTR` Classes | Analytical Use |
| :--- | :--- | :--- | :--- |
| **`clear_wsa`** (`clear_wsa_sqm`, `clear_wsa_pct`) | `1` *(Open Water)* | `1` *(Open Water)* | Conservative open-water extent; directly comparable between DSWx-HLS and DSWx-S1. |
| **`all_wsa`** (`all_wsa_sqm`, `all_wsa_pct`) | `1`, `2` *(Open + Partial Surface Water)* | `1`, `3` *(Open Water + Inundated Vegetation)* | Total detected water including mixed shorelines (HLS) or flooded vegetation (S1). |

### 2.4 Percentage Normalization

All percentage columns—`clear_wsa_pct`, `all_wsa_pct`, `valid_coverage_pct`, and `invalid_coverage_pct`—are computed relative to the **total number of pixels inside the polygon** ($N_{\text{total}}$):

$$\text{clear\_wsa\_pct} = \frac{N_{\text{clear\_water}}}{N_{\text{total}}} \times 100, \qquad \text{all\_wsa\_pct} = \frac{N_{\text{all\_water}}}{N_{\text{total}}} \times 100$$

$$\text{valid\_coverage\_pct} = \frac{N_{\text{valid}}}{N_{\text{total}}} \times 100, \qquad \text{invalid\_coverage\_pct} = \frac{N_{\text{invalid}}}{N_{\text{total}}} \times 100$$

where $N_{\text{valid}}$ counts classes `(0, 1, 2)` for DSWx-HLS and `(0, 1, 3)` for DSWx-S1, and $N_{\text{invalid}} = N_{\text{total}} - N_{\text{valid}}$. This guarantees:

$$\text{clear\_wsa\_pct} \le \text{all\_wsa\_pct} \le \text{valid\_coverage\_pct} \le 100\%$$

Normalizing against $N_{\text{total}}$ rather than $N_{\text{valid}}$ prevents artificially inflated water percentages on heavily clouded dates where only a small cloud-free gap over the central water pool is visible.

---

## 3. MGRS Tiling System and Granule Nomenclature

### 3.1 MGRS Spatial Grid

Both DSWx-HLS and DSWx-S1 conform to the **Military Grid Reference System (MGRS)** tiling grid projected into local **Universal Transverse Mercator (UTM)** zones:

* **Tile Dimensions:** Each MGRS tile covers **$109.8\text{ km} \times 109.8\text{ km}$**, comprising **$3{,}660\text{ rows} \times 3{,}660\text{ columns}$** at $30\text{ m}$ pixel spacing.
* **Tile Overlap:** Each tile extends **$4{,}900\text{ m}$ ($4.9\text{ km}$) in each direction** beyond the nominal $100{,}000\text{ m}$ ($100\text{ km}$) MGRS grid square, resulting in a **$9.8\text{ km}$ ($9{,}800\text{ m}$) overlap** between adjacent tiles along shared borders.
* **Tile Identifier Format:** `T` + 2-digit UTM zone (`01`–`60`) + 1-letter latitude band (omitting `I` and `O`) + 2-letter 100 km grid square column and row letters (also omitting `I` and `O`)—for example, `T44QKE` (`44` = UTM zone, `Q` = latitude band, `KE` = 100 km square).
* **Polygon Coverage Regimes:**
  1. **Single-tile polygon:** Contained entirely within one MGRS tile.
  2. **Overlap-zone polygon:** Contained entirely within the $9.8\text{ km}$ overlap shared by two or more MGRS tiles. Because adjacent satellite orbital tracks often illuminate neighboring tiles on different dates, querying all covering tiles increases observation frequency.
  3. **Multi-tile (border-crossing) polygon:** Spans across tile boundaries so no single tile covers it completely; it must be partitioned into disjoint parts to prevent double-counting the overlap zone.

### 3.2 Granule Nomenclature

A **granule** represents a single satellite acquisition over a single MGRS tile. Every OPERA DSWx granule ID and `_B01_WTR.tif` filename follows a fixed underscore-delimited structure:

```text
Project_Level_ProductShortName-Source_TileID_AcquisitionDateTime_ProductionDateTime_Sensor_PixelSpacing_ProductVersion_LayerNumber_LayerName.tif
```

**Examples:**
```text
DSWx-HLS:  OPERA_L3_DSWx-HLS_T44QKE_20260501T051200Z_20260503T112015Z_S2C_30_v1.0_B01_WTR.tif
DSWx-S1:   OPERA_L3_DSWx-S1_T44QKE_20260510T123045Z_20260511T041522Z_S1C_30_v1.0_B01_WTR.tif
```

| Token | Field | Valid Values / Format | Description |
| :---: | :--- | :--- | :--- |
| 1 | Project | `OPERA` | NASA OPERA program identifier. |
| 2 | Processing Level | `L3` | Level-3 gridded, analysis-ready geophysical product. |
| 3 | Product & Source | `DSWx-HLS` or `DSWx-S1` | Dynamic Surface Water Extent from optical HLS or Sentinel-1 SAR. |
| 4 | MGRS Tile ID | `T<Zone><Band><Sq>` (e.g., `T44QKE`) | MGRS tile identifier. |
| 5 | Acquisition Date/Time | `YYYYMMDDTHHMMSSZ` | Satellite overpass timestamp in UTC. |
| 6 | Production Date/Time | `YYYYMMDDTHHMMSSZ` | OPERA granule generation/reprocessing timestamp in UTC. |
| 7 | Sensor | HLS: `L8`, `L9`, `S2A`, `S2B`, `S2C`<br>S1: `S1A`, `S1C`, `S1D` *(schema also supports historical `S1B`)* | Source satellite sensor. |
| 8 | Pixel Spacing | `30` | Spatial resolution in meters ($30\text{ m}$). |
| 9 | Product Version | `v<major>.<minor>` (e.g., `v1.0`) | OPERA algorithm/product specification version. |
| 10 | Layer *(GeoTIFF)* | `B01_WTR.tif` | Layer number (`B01`) and layer name (`WTR` — primary water classification). |

All timestamps in granule identifiers and output CSV files are in **UTC (`Z`)**. To convert to Indian Standard Time (IST), add **+05:30** (e.g., `05:12:00Z` = `10:42:00 IST`).

---

## 4. End-to-End Processing Methodology (`dswx`)

The `dswx` application executes a deterministic 10-stage workflow for every input GeoJSON FeatureCollection.

### Stage 1: Parameter Resolution and NASA Earthdata Authentication
1. The CLI resolves the input GeoJSON path, output CSV path (default `<input>_dswx.csv`), satellite sources (`hls`, `s1`, or both), and one or more `(start, end)` date ranges. Any omitted required parameter is collected interactively, including a confirmation prompt for exporting polygon-clipped GeoTIFF rasters. Passing `--download-rasters` or `--no-download-rasters` explicitly bypasses the interactive raster prompt for non-interactive execution.
2. Credentials are authenticated via **NASA Earthdata Login** (`urs.earthdata.nasa.gov`) and persisted locally for subsequent runs.

### Stage 2: Geometry Normalization, Attribute Preservation, and Geodesic Area
For each feature in the GeoJSON:
1. The geometry is validated as `Polygon` or `MultiPolygon`, forced to 2D (stripping any Z coordinates), and repaired automatically via `make_valid` if minor topological errors exist.
2. All user-defined GeoJSON feature attributes (e.g., `name`, `district`, `id`) are preserved in first-seen order and carried into every output CSV.
3. The reference polygon area (`polygon_area_sqm`) is computed directly on the **WGS84 ellipsoid** using geodesic geometry calculations, avoiding UTM projection scale distortion.

### Stage 3: Catalog Search via NASA CMR
Using each polygon's WGS84 bounding box and each requested date range (`YYYY-MM-DDT00:00:00` through `YYYY-MM-DDT23:59:59`), `dswx` queries NASA's **Common Metadata Repository (CMR)** for `OPERA_L3_DSWX-HLS_V1` and/or `OPERA_L3_DSWX-S1_V1` granules. Only lightweight metadata (granule IDs, acquisition and production timestamps, and external `_B01_WTR.tif` HTTPS links) are retrieved. Duplicate hits returned across overlapping date ranges are deduplicated prior to raster access.

### Stage 4: MGRS Tile Coverage Classification
To classify how a polygon intersects the MGRS grid without transferring full tiles, `dswx` opens only the GeoTIFF header of a single representative granule per MGRS tile (trying up to 3 granules per tile on transient read failure) to obtain its exact UTM CRS and bounding box. Projecting the polygon into each tile's CRS (with a $0.05\text{ m}$ boundary tolerance to absorb floating-point WGS84↔UTM round-trip drift) yields one of three cases:

* **Single-Tile Coverage:** Exactly one MGRS tile completely covers the polygon.
* **Overlap-Zone Coverage:** Two or more MGRS tiles completely cover the polygon. All covering tiles are retained and ranked by Euclidean distance from the polygon centroid to the tile centroid.
* **Multi-Tile (Border-Crossing) Coverage:** No single MGRS tile covers the polygon; processing proceeds to Stage 5.

### Stage 5: MECE Partitioning for Multi-Tile Polygons
To prevent double-counting the $9.8\text{ km}$ inter-tile overlap on border-crossing polygons, `dswx` decomposes the polygon into **Mutually Exclusive, Collectively Exhaustive (MECE)** disjoint sub-polygons:

1. Among remaining available tiles, the tile intersecting the largest WGS84 geodesic area of the remaining polygon is selected and clipped out as `part1`.
2. That clipped geometry is subtracted from the remaining polygon, and the step repeats (`part2`, `part3`, …) until covered.
3. Edge slivers smaller than one 30 m pixel ($900\text{ m}^2$) are discarded.
4. **Completeness Check:** If available tiles leave an uncovered remainder $\ge 900\text{ m}^2$, the polygon is skipped (`skipped = true`, `skip_reason = incomplete_tile_coverage`) rather than emitting an incomplete water total.

Each disjoint part is processed independently through Stages 6–8, written to its own CSV under `<output>_splits/`, and recombined in Stage 9.

### Stage 6: Two-Stage Pass Deduplication
Duplicate observations within `--dedup-tolerance-minutes` (default **5 minutes**) are resolved in two stages:

* **Stage A — Reprocessed Granule Deduplication (Pre-Read):** Granules sharing `(source, MGRS tile, sensor)` within the tolerance window are clustered, keeping only the granule with the **latest OPERA production timestamp**. Superseded versions are dropped before any pixel reads occur.
* **Stage B — Cross-Tile and Cross-Sensor Resolution:**
  * *Same sensor across overlapping tiles:* Covering tiles are evaluated in centroid-proximity order. If the primary tile has `0` swath-edge Fill/NoData (`255`) pixels inside the polygon, alternate covering tiles are not read. If fill pixels (`255`) or a read error occur, alternate covering tiles are checked and the tile with the lowest `invalid_coverage_pct` (then fewest fill pixels) wins.
  * *Distinct sensors within the tolerance window (e.g., Landsat and Sentinel-2):* Both sensors are evaluated, and the pass with the **lowest `invalid_coverage_pct` (highest valid coverage)** wins, breaking ties by latest production timestamp and closest tile centroid.

### Stage 7: Windowed COG Streaming and Pixel Accounting
Using GDAL `/vsicurl/` HTTP multi-range requests (configured with retry handling, Earthdata netrc authentication, and session cookies), `dswx` streams only the minimal pixel window bounding each polygon from remote `_B01_WTR.tif` COGs:

1. The polygon is reprojected to the granule's UTM CRS, and the enclosing pixel window is read.
2. A polygon raster mask selects pixels whose centers lie inside the polygon (`all_touched=False`), automatically falling back to `all_touched=True` for narrow/sub-pixel polygons that miss 30 m pixel centers.
3. Pixels are counted across `clear_water`, `all_water`, `valid`, `invalid`, and `total` categories and multiplied by the tile's exact pixel area ($|a \times e|$, nominally $900\text{ m}^2$) to produce `clear_wsa_sqm`, `clear_wsa_pct`, `all_wsa_sqm`, `all_wsa_pct`, `invalid_coverage_sqm`, `invalid_coverage_pct`, and `valid_coverage_pct`.
4. When raster export is enabled, the polygon-masked raster is written as a DEFLATE-compressed GeoTIFF preserving its UTM CRS, geotransform, NoData value, and original OPERA colormap.

### Stage 8: Per-Date-Range HLS Temporal Compositing (Max-Water Mosaic)
Whenever `hls` is enabled, `dswx` builds a pixel-wise **temporal mosaic** for each requested date range during the same COG streaming pass (zero additional network requests). Every deduplicated HLS pass whose UTC acquisition timestamp falls within `[start 00:00:00Z, end 23:59:59Z]` updates a `uint8` running accumulator using a strict **max-water priority lookup table**:

| Priority | `B01_WTR` Code | Class | Effect on Post-Mosaic Metrics |
| :---: | :---: | :--- | :--- |
| **1 (Highest)** | `1` | Open Water | Counted in `max_clear_wsa`, `max_all_wsa`, and `valid` |
| **2** | `2` | Partial Surface Water | Counted in `max_all_wsa` and `valid` |
| **3** | `0` | Not Water | Counted in `valid` only |
| **4** | `252`, `253`, `254` | Snow/Ice, Cloud/Shadow, Ocean | Remains `invalid` only if never valid on any pass in the date range |
| **5 (Lowest)** | `255` | Fill / NoData | Remains `invalid` only if never observed on any pass in the date range |

* **Overlap-Zone Alignment:** The accumulator grid is anchored to the first contributing HLS observation's CRS and geotransform. Observations from alternate overlapping tiles with a different CRS, transform, or grid shape are reprojected onto the anchor grid via **nearest-neighbor resampling** (`Resampling.nearest`) so categorical class codes are preserved without interpolation.
* **Split-Polygon Aggregation:** Each MECE part is composited independently per date range and then aggregated into one whole-polygon mosaic row by summing `max_clear_wsa_sqm`, `max_all_wsa_sqm`, `invalid_coverage_sqm`, and pixel-area-weighted percentages across all parts. If a split part has zero HLS observations in a date range, its geodesic area (`part.area_sqm`) is added to total and invalid area, and `parts_with_data` reflects partial coverage explicitly.
* **Mosaic GeoTIFF Export:** When raster export is enabled, each per-date-range mosaic GeoTIFF (with native CRS and OPERA colormap) is saved under `<output>_rasters/<polygon>/mosaics/` (or `<output>_rasters/<polygon>/<part_id>/mosaics/` for split polygons).

### Stage 9: Temporal Joining of Split Polygon Parts (Per-Pass Time Series)
For multi-tile split polygons, individual part observations are reassembled into whole-polygon time-series records:

1. **Same-Product Matching:** Parts are joined strictly within `DSWx-HLS` or within `DSWx-S1`.
2. **Validity Pre-Filter:** Failed reads and 100%-invalid (`valid_pixels == 0`) part observations are excluded before matching.
3. **Time-Window Enumeration:** All $k$-part combinations whose total time spread ($\max(t_i) - \min(t_i)$) is within `--join-tolerance-days` (default **3 days**) are enumerated using sliding-window binary search.
4. **Ranking and 1-to-1 Assignment:** Candidate tuples are ranked by **highest combined `valid_coverage_pct` first**, then **smallest `time_diff_hours`**, and locked greedily so no part observation is reused across multiple joined rows.
5. **Aggregation and Audit Trail:** Areas (`clear_wsa_sqm`, `all_wsa_sqm`, `invalid_coverage_sqm`) are summed, percentages are computed as pixel-area-weighted ratios across all joined parts, and full per-part provenance is recorded in `joined_parts_detail`.

### Stage 10: Terminal Output and File Generation
* **Terminal Display:** Progress lines report coverage and water spread **percentages only** (`valid`, `clear_wsa`, `all_wsa` per pass; `valid`, `invalid`, `max_clear_wsa`, `max_all_wsa` per HLS mosaic), followed by a summary table of polygon, row, and raster counts.
* **Output Artifacts:**
  1. **Main Time-Series CSV** (`<input>_dswx.csv` or `-o <path>`): One row per polygon and pass across all date ranges, including both `*_sqm` and `*_pct` columns.
  2. **HLS Temporal Mosaic CSV** (`<output>_hls_mosaic.csv`): Written automatically whenever `hls` is enabled; one row per polygon per date range.
  3. **Split Polygon CSVs** (`<output>_splits/`): Written only for multi-tile polygons (`<polygon>_part1.csv`, …, and `<polygon>_joined.csv`).
  4. **Clipped GeoTIFF Rasters** (`<output>_rasters/`, optional): Per-pass clipped GeoTIFFs and per-date-range HLS mosaic GeoTIFFs preserving CRS and OPERA color tables.

---

## 5. Diagnostic `skip_reason` Codes and Analytical Guidance

### 5.1 Standardized `skip_reason` Values

Every polygon and date range is accounted for explicitly. When a valid measurement cannot be produced, `skipped` is set to `true` with one of the following diagnostic reasons:

| `skip_reason` | Cause | Recommended Action |
| :--- | :--- | :--- |
| `no_granules` | No matching OPERA granules were found in NASA CMR for the polygon and date range(s). | Expand the date range or verify that the GeoJSON uses WGS84 (`EPSG:4326`). |
| `no_hls_granules` | *(HLS Mosaic CSV only)* Zero HLS optical passes occurred within the specific date range. | Expand that date window if an HLS composite is needed. |
| `incomplete_tile_coverage` | A multi-tile polygon had granules covering only a subset of its intersecting MGRS tiles, leaving $\ge 900\text{ m}^2$ uncovered. | Expand the date range so all covering MGRS tiles have observations. |
| `no_valid_join` | A split polygon had per-part data, but no valid (non-100%-invalid) combination across all parts fell within `--join-tolerance-days`. | Increase `--join-tolerance-days` or inspect the per-part CSVs under `<output>_splits/`. |
| `read_error` | Remote COG header or windowed pixel reads failed after HTTP retries. | Verify network connectivity and NASA Earthdata Login credentials, then re-run. |

### 5.2 Interpretation Guidelines

* **Check `valid_coverage_pct` on single-date rows:** Sudden single-date reductions in optical `clear_wsa_pct` frequently correspond to cloud obscuration (`valid_coverage_pct < 100%`) rather than water loss.
* **Use `<output>_hls_mosaic.csv` for cloud-affected intervals:** Temporal compositing across multiple passes reduces intermittent cloud cover and quantifies residual `invalid_coverage_pct` alongside `max_clear_wsa` and `max_all_wsa`.
* **Assess the `all_wsa` − `clear_wsa` spread:** In DSWx-HLS, a wide gap indicates extensive shallow/receding shorelines or narrow channels (`Partial Surface Water`). In DSWx-S1, a wide gap indicates standing water beneath emergent vegetation or flooded perimeter crops (`Inundated Vegetation`).
* **Inspect `252` (Snow/Ice) in tropical/warm regions:** Because DSWx-HLS inherits `Fmask` snow/ice flags directly, elevated `invalid_coverage_pct` over turbid reservoirs in non-snow regions can reflect sediment-rich water misclassified as class `252`; inspecting the clipped GeoTIFF in QGIS or cross-checking with `DSWx-S1` resolves such cases.
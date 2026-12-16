from __future__ import annotations

import json
import math
import os
import platform
import re
import tempfile
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Callable

import earthaccess
import numpy as np
import rasterio
from pyproj import Geod, Transformer
from rasterio.errors import RasterioIOError
from rasterio.features import geometry_mask
from rasterio.windows import Window, from_bounds
from shapely import force_2d
from shapely.geometry import box, shape
from shapely.geometry.base import BaseGeometry
from shapely.geometry.polygon import orient
from shapely.ops import transform as shapely_transform

# NASA CMR collection short names
COLLECTIONS: dict[str, str] = {
    "hls": "OPERA_L3_DSWX-HLS_V1",
    "s1": "OPERA_L3_DSWX-S1_V1",
}

PRODUCT_LABELS: dict[str, str] = {
    "hls": "DSWx-HLS",
    "s1": "DSWx-S1",
}

# Product-specific B01_WTR pixel class definitions:
#
# OPERA_L3_DSWX-HLS_V1 (B01_WTR):
#   0   = Not Water (valid)
#   1   = Open Water (valid, water)
#   2   = Partial Surface Water (valid, water)
#   252 = Snow/Ice (invalid)
#   253 = Cloud / Cloud Shadow (invalid)
#   254 = Ocean Masked (invalid)
#   255 = Fill Value / NoData (invalid)
#
# OPERA_L3_DSWX-S1_V1 (B01_WTR):
#   0   = Not Water (valid)
#   1   = Open Water (valid, water)
#   3   = Inundated Vegetation (valid, water)
#   250 = HAND Masked (invalid)
#   251 = Radar Layover / Shadow Masked (invalid)
#   254 = Ocean Masked (invalid)
#   255 = Fill Value / NoData (invalid)
CLASS_RULES: dict[str, dict[str, tuple[int, ...]]] = {
    "hls": {
        "water": (1, 2),
        "valid": (0, 1, 2),
    },
    "s1": {
        "water": (1, 3),
        "valid": (0, 1, 3),
    },
}

# Sentinel-2 MGRS tile token inside OPERA granule names (e.g., T18TWL, T44QKE)
MGRS_TILE_RE = re.compile(r"_(T\d{2}[A-Z]{3})_")

WGS84_GEOD = Geod(ellps="WGS84")


@dataclass
class GranuleHit:
    granule_id: str
    collection_key: str
    mgrs_tile: str
    acquisition_dt: str
    wtr_url: str


def compute_geodesic_area_sqm(geom_wgs84: BaseGeometry) -> float:
    """Compute exact WGS84 ellipsoidal area in square meters (handles 3D coords and MultiPolygons)."""
    geom_2d = force_2d(geom_wgs84)
    polys = geom_2d.geoms if geom_2d.geom_type == "MultiPolygon" else [geom_2d]
    total_area = 0.0
    for poly in polys:
        oriented = orient(poly, sign=1.0)
        area, _ = WGS84_GEOD.geometry_area_perimeter(oriented)
        total_area += abs(area)
    return round(total_area, 2)


def extract_mgrs_tile(granule_id: str) -> str:
    """Extract the Sentinel-2 MGRS tile ID (e.g., T18TWL) from an OPERA granule ID."""
    match = MGRS_TILE_RE.search(granule_id)
    if match:
        return match.group(1)
    for part in granule_id.split("_"):
        if len(part) == 6 and part.startswith("T") and part[1:3].isdigit() and part[3:].isalpha():
            return part
    return "UNKNOWN"


def extract_wtr_url(granule: Any) -> str | None:
    """Return the HTTPS URL for the primary _B01_WTR.tif GeoTIFF asset."""
    links = granule.data_links(access="external") or granule.data_links()
    for url in links:
        if url.lower().endswith("_b01_wtr.tif"):
            return url
    return None


def extract_datetime_iso(granule: Any, granule_id: str) -> str:
    """Extract UTC acquisition timestamp from CMR metadata or granule filename."""
    umm = granule.get("umm", {}) if isinstance(granule, dict) else {}
    temporal = umm.get("TemporalExtent", {}).get("RangeDateTime", {})
    begin_dt = temporal.get("BeginningDateTime")
    if begin_dt:
        return begin_dt

    ts_match = re.search(r"_(\d{8}T\d{6}Z)_", granule_id)
    if ts_match:
        dt = datetime.strptime(ts_match.group(1), "%Y%m%dT%H%M%SZ")
        return dt.strftime("%Y-%m-%dT%H:%M:%SZ")
    return ""


def search_granules_for_polygon(
    geom_wgs84: BaseGeometry,
    from_date: str,
    to_date: str,
    sources: list[str],
) -> list[GranuleHit]:
    """Query NASA CMR via earthaccess for OPERA DSWx-HLS and/or DSWx-S1 granules."""
    minx, miny, maxx, maxy = force_2d(geom_wgs84).bounds
    temporal_range = (f"{from_date}T00:00:00", f"{to_date}T23:59:59")
    hits: list[GranuleHit] = []

    for src in sources:
        short_name = COLLECTIONS[src]
        results = earthaccess.search_data(
            short_name=short_name,
            bounding_box=(minx, miny, maxx, maxy),
            temporal=temporal_range,
        )
        for item in results:
            umm = item.get("umm", {}) if isinstance(item, dict) else {}
            meta = item.get("meta", {}) if isinstance(item, dict) else {}
            granule_id = umm.get("GranuleUR") or meta.get("native-id") or "UNKNOWN"
            wtr_url = extract_wtr_url(item)
            if not wtr_url:
                continue
            hits.append(
                GranuleHit(
                    granule_id=granule_id,
                    collection_key=src,
                    mgrs_tile=extract_mgrs_tile(granule_id),
                    acquisition_dt=extract_datetime_iso(item, granule_id),
                    wtr_url=wtr_url,
                )
            )

    hits.sort(key=lambda h: (h.acquisition_dt, h.collection_key, h.granule_id))
    return hits


def resolve_netrc_path(temp_dir: Path) -> Path | None:
    """
    Locate the Earthdata netrc file (~/_netrc on Windows, ~/.netrc on Linux/macOS).
    If credentials were supplied via EARTHDATA_USERNAME/EARTHDATA_PASSWORD without a
    netrc file on disk, materialize a temporary netrc inside temp_dir for GDAL.
    """
    netrc_name = "_netrc" if platform.system() == "Windows" else ".netrc"
    home_netrc = Path.home() / netrc_name
    if home_netrc.exists():
        return home_netrc

    username = os.environ.get("EARTHDATA_USERNAME")
    password = os.environ.get("EARTHDATA_PASSWORD")
    if username and password:
        tmp_netrc = temp_dir / netrc_name
        tmp_netrc.write_text(
            f"machine urs.earthdata.nasa.gov login {username} password {password}\n",
            encoding="utf-8",
        )
        if platform.system() != "Windows":
            tmp_netrc.chmod(0o600)
        return tmp_netrc

    return None


def build_gdal_env_options(temp_dir: Path) -> dict[str, str]:
    """Configure GDAL /vsicurl/ for NASA Earthdata Cloud COG streaming without leaking auth headers to S3 redirects."""
    cookie_path = temp_dir / "edl_cookies.txt"
    env_opts: dict[str, str] = {
        "GDAL_DISABLE_READDIR_ON_OPEN": "EMPTY_DIR",
        "CPL_VSIL_CURL_ALLOWED_EXTENSIONS": ".tif,.tiff",
        "GDAL_HTTP_MULTIRANGE": "YES",
        "GDAL_HTTP_MERGE_CONSECUTIVE_RANGES": "YES",
        "GDAL_HTTP_MAX_RETRY": "5",
        "GDAL_HTTP_RETRY_DELAY": "1",
        "GDAL_HTTP_COOKIEFILE": str(cookie_path),
        "GDAL_HTTP_COOKIEJAR": str(cookie_path),
        "GDAL_HTTP_NETRC": "YES",
    }
    netrc_path = resolve_netrc_path(temp_dir)
    if netrc_path is not None:
        env_opts["GDAL_HTTP_NETRC_FILE"] = str(netrc_path)
    return env_opts


def select_single_covering_tile(
    geom_wgs84: BaseGeometry,
    hits: list[GranuleHit],
) -> tuple[str | None, list[GranuleHit], list[str]]:
    """
    Determine whether a single MGRS tile completely contains geom_wgs84.

    Because adjacent Sentinel-2 MGRS tiles overlap by ~9.8 km, CMR queries can return
    multiple tiles even when one tile fully covers a small polygon. Checking each tile's
    actual raster extent distinguishes:
      - Polygon fully contained in >= 1 tile -> pick the best-centered single tile (no mosaic needed).
      - Polygon straddling tile boundary (no single tile contains it) -> return (None, [], all_tiles).
    """
    by_tile: dict[str, list[GranuleHit]] = {}
    for hit in hits:
        by_tile.setdefault(hit.mgrs_tile, []).append(hit)

    all_tiles = sorted(by_tile.keys())
    geom_2d = force_2d(geom_wgs84)

    covering_candidates: list[tuple[float, str]] = []
    for tile_id, tile_hits in by_tile.items():
        # Inspect header of the first readable granule in this tile (all granules in a tile share the MGRS grid)
        for sample_hit in tile_hits[:3]:
            try:
                with rasterio.open(sample_hit.wtr_url) as src:
                    transformer = Transformer.from_crs("EPSG:4326", src.crs, always_xy=True)
                    geom_proj = shapely_transform(transformer.transform, geom_2d)
                    tile_box = box(*src.bounds)
                    if tile_box.covers(geom_proj):
                        dist_to_center = geom_proj.centroid.distance(tile_box.centroid)
                        covering_candidates.append((dist_to_center, tile_id))
                break
            except RasterioIOError:
                continue

    if not covering_candidates:
        return None, [], all_tiles

    covering_candidates.sort(key=lambda item: (item[0], item[1]))
    chosen_tile = covering_candidates[0][1]
    return chosen_tile, by_tile[chosen_tile], all_tiles


def compute_pixel_metrics(
    poly_values: np.ndarray,
    pixel_area_sqm: float,
    collection_key: str,
) -> tuple[float, float, float]:
    """Compute (WaterSpreadAreaSqM, InvalidCoverageSqM, InvalidCoveragePct) from masked pixel values."""
    total_pixels = int(poly_values.size)
    if total_pixels == 0:
        return 0.0, 0.0, 0.0

    rules = CLASS_RULES[collection_key]
    water_pixels = int(np.count_nonzero(np.isin(poly_values, rules["water"])))
    valid_pixels = int(np.count_nonzero(np.isin(poly_values, rules["valid"])))
    invalid_pixels = total_pixels - valid_pixels

    water_area_sqm = round(water_pixels * pixel_area_sqm, 2)
    invalid_area_sqm = round(invalid_pixels * pixel_area_sqm, 2)
    invalid_pct = round((invalid_pixels / total_pixels) * 100.0, 2)
    return water_area_sqm, invalid_area_sqm, invalid_pct


def analyze_polygon_on_granule(
    geom_wgs84: BaseGeometry,
    wtr_url: str,
    collection_key: str,
) -> tuple[float, float, float]:
    """Stream the polygon bounding window from a remote _B01_WTR.tif COG and compute metrics."""
    geom_2d = force_2d(geom_wgs84)

    with rasterio.open(wtr_url) as src:
        transformer = Transformer.from_crs("EPSG:4326", src.crs, always_xy=True)
        geom_proj = shapely_transform(transformer.transform, geom_2d)

        raw_win = from_bounds(*geom_proj.bounds, transform=src.transform)
        col_off = max(0, math.floor(raw_win.col_off))
        row_off = max(0, math.floor(raw_win.row_off))
        col_end = min(src.width, math.ceil(raw_win.col_off + raw_win.width))
        row_end = min(src.height, math.ceil(raw_win.row_off + raw_win.height))
        window = Window(col_off, row_off, max(0, col_end - col_off), max(0, row_end - row_off))

        if window.width <= 0 or window.height <= 0:
            return 0.0, 0.0, 0.0

        data = src.read(1, window=window)
        win_transform = src.window_transform(window)

        inside_poly = geometry_mask(
            [geom_proj],
            out_shape=data.shape,
            transform=win_transform,
            invert=True,
            all_touched=False,
        )

        # Fallback for very narrow/small polygons that miss 30m pixel centers
        if not np.any(inside_poly):
            inside_poly = geometry_mask(
                [geom_proj],
                out_shape=data.shape,
                transform=win_transform,
                invert=True,
                all_touched=True,
            )

        poly_values = data[inside_poly]
        pixel_area_sqm = abs(src.transform.a * src.transform.e)
        return compute_pixel_metrics(poly_values, pixel_area_sqm, collection_key)


def process_geojson(
    input_path: Path,
    output_path: Path,
    from_date: str,
    to_date: str,
    sources: list[str],
    progress_callback: Callable[[str], None] | None = None,
) -> dict[str, int]:
    """
    Process all polygons in input_path and write long-format (Format 1) time-series
    GeoJSON to output_path.
    """
    with input_path.open("r", encoding="utf-8") as f:
        fc = json.load(f)

    if fc.get("type") != "FeatureCollection" or not isinstance(fc.get("features"), list):
        raise ValueError("Input file must be a valid GeoJSON FeatureCollection.")

    auth = earthaccess.login(persist=True)
    if not auth.authenticated:
        raise RuntimeError(
            "NASA Earthdata Login authentication failed. "
            "Verify your credentials at https://urs.earthdata.nasa.gov/."
        )

    output_features: list[dict[str, Any]] = []
    stats = {
        "polygons_total": len(fc["features"]),
        "polygons_skipped_overlap": 0,
        "polygons_no_data": 0,
        "granule_read_errors": 0,
        "records_emitted": 0,
    }

    with tempfile.TemporaryDirectory(prefix="opera_dswx_") as tmp_dir_str:
        gdal_env = build_gdal_env_options(Path(tmp_dir_str))

        with rasterio.Env(**gdal_env):
            for idx, feature in enumerate(fc["features"], start=1):
                props = feature.get("properties") or {}
                poly_name = props.get("name", f"Polygon {idx}")
                geom_dict = feature.get("geometry")

                if not geom_dict:
                    continue

                geom_wgs84 = force_2d(shape(geom_dict))
                if geom_wgs84.geom_type not in ("Polygon", "MultiPolygon"):
                    raise ValueError(
                        f"Feature '{poly_name}' has geometry type '{geom_wgs84.geom_type}'; "
                        "only Polygon and MultiPolygon are supported."
                    )

                area_sqm = compute_geodesic_area_sqm(geom_wgs84)

                if progress_callback:
                    progress_callback(
                        f"[{idx}/{stats['polygons_total']}] Searching granules for '{poly_name}'..."
                    )

                hits = search_granules_for_polygon(geom_wgs84, from_date, to_date, sources)

                # Case 1: No granules found in requested date range
                if not hits:
                    stats["polygons_no_data"] += 1
                    stats["records_emitted"] += 1
                    output_features.append(
                        {
                            "type": "Feature",
                            "geometry": geom_dict,
                            "properties": {
                                **props,
                                "name": poly_name,
                                "Product": None,
                                "DateTime": None,
                                "Grid/Granule used": None,
                                "AreaofPolygon": area_sqm,
                                "WaterSpreadAreaSqM": None,
                                "Invalid coverage in SqM within Polygon": None,
                                "InvalidCoveragePct": None,
                                "skipped": "yes",
                                "skipped_overlap": "no",
                            },
                        }
                    )
                    continue

                chosen_tile, tile_hits, all_tiles = select_single_covering_tile(geom_wgs84, hits)

                # Case 2: Polygon spans across MGRS grid boundaries (no single tile covers it) -> skip
                if chosen_tile is None:
                    stats["polygons_skipped_overlap"] += 1
                    stats["records_emitted"] += 1
                    if progress_callback:
                        progress_callback(
                            f"  [yellow]Skipping '{poly_name}': spans multiple MGRS grids ({', '.join(all_tiles)})[/yellow]"
                        )
                    output_features.append(
                        {
                            "type": "Feature",
                            "geometry": geom_dict,
                            "properties": {
                                **props,
                                "name": poly_name,
                                "Product": None,
                                "DateTime": None,
                                "Grid/Granule used": ", ".join(all_tiles),
                                "AreaofPolygon": area_sqm,
                                "WaterSpreadAreaSqM": None,
                                "Invalid coverage in SqM within Polygon": None,
                                "InvalidCoveragePct": None,
                                "skipped": "yes",
                                "skipped_overlap": "yes",
                            },
                        }
                    )
                    continue

                # Case 3: Single covering MGRS tile -> compute metrics for every acquisition
                for hit in tile_hits:
                    if progress_callback:
                        progress_callback(
                            f"  -> {poly_name} | {PRODUCT_LABELS[hit.collection_key]} | {hit.acquisition_dt} | {hit.granule_id}"
                        )
                    try:
                        water_sqm, invalid_sqm, invalid_pct = analyze_polygon_on_granule(
                            geom_wgs84, hit.wtr_url, hit.collection_key
                        )
                        skipped_flag = "no"
                    except RasterioIOError as exc:
                        stats["granule_read_errors"] += 1
                        water_sqm, invalid_sqm, invalid_pct = None, None, None
                        skipped_flag = "yes"
                        if progress_callback:
                            progress_callback(
                                f"  [red]Warning: failed reading {hit.granule_id} ({exc})[/red]"
                            )

                    stats["records_emitted"] += 1
                    output_features.append(
                        {
                            "type": "Feature",
                            "geometry": geom_dict,
                            "properties": {
                                **props,
                                "name": poly_name,
                                "Product": PRODUCT_LABELS[hit.collection_key],
                                "DateTime": hit.acquisition_dt,
                                "Grid/Granule used": hit.granule_id,
                                "AreaofPolygon": area_sqm,
                                "WaterSpreadAreaSqM": water_sqm,
                                "Invalid coverage in SqM within Polygon": invalid_sqm,
                                "InvalidCoveragePct": invalid_pct,
                                "skipped": skipped_flag,
                                "skipped_overlap": "no",
                            },
                        }
                    )

    output_fc = {
        "type": "FeatureCollection",
        "features": output_features,
    }
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with output_path.open("w", encoding="utf-8") as f:
        json.dump(output_fc, f, indent=2)

    return stats
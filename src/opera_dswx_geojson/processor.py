from __future__ import annotations

import bisect
import csv
import json
import math
import os
import platform
import re
import tempfile
from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any, Callable

import earthaccess
import numpy as np
import rasterio
from pyproj import Geod, Transformer
from rasterio.errors import RasterioIOError
from rasterio.features import geometry_mask
from rasterio.warp import Resampling, reproject
from rasterio.windows import Window, from_bounds
from shapely import force_2d, make_valid
from shapely.geometry import GeometryCollection, MultiPolygon, Polygon, box, shape
from shapely.geometry.base import BaseGeometry
from shapely.geometry.polygon import orient
from shapely.ops import transform as shapely_transform
from shapely.ops import unary_union

# NASA CMR collection short names
COLLECTIONS: dict[str, str] = {
    "hls": "OPERA_L3_DSWX-HLS_V1",
    "s1": "OPERA_L3_DSWX-S1_V1",
}

PRODUCT_LABELS: dict[str, str] = {
    "hls": "DSWx-HLS",
    "s1": "DSWx-S1",
}

HLS_MOSAIC_PRODUCT_LABEL = "DSWx-HLS-Mosaic"

# Product-specific B01_WTR pixel class definitions:
#
# OPERA_L3_DSWX-HLS_V1 (B01_WTR):
#   0   = Not Water (valid)
#   1   = Open Water (valid, clear_water & all_water)
#   2   = Partial Surface Water (valid, all_water)
#   252 = Snow/Ice (invalid)
#   253 = Cloud / Cloud Shadow (invalid)
#   254 = Ocean Masked (invalid)
#   255 = Fill Value / NoData (invalid)
#
# OPERA_L3_DSWX-S1_V1 (B01_WTR):
#   0   = Not Water (valid)
#   1   = Open Water (valid, clear_water & all_water)
#   3   = Inundated Vegetation (valid, all_water)
#   250 = HAND Masked (invalid)
#   251 = Radar Layover / Shadow Masked (invalid)
#   254 = Ocean Masked (invalid)
#   255 = Fill Value / NoData (invalid)
CLASS_RULES: dict[str, dict[str, tuple[int, ...]]] = {
    "hls": {
        "clear_water": (1,),
        "all_water": (1, 2),
        "valid": (0, 1, 2),
    },
    "s1": {
        "clear_water": (1,),
        "all_water": (1, 3),
        "valid": (0, 1, 3),
    },
}

FILL_VALUE = 255
DEFAULT_DEDUP_TOLERANCE_MINUTES = 5.0
DEFAULT_JOIN_TOLERANCE_DAYS = 3.0
MIN_SPLIT_PART_AREA_SQM = 900.0  # 1 pixel at 30 m resolution
COVER_TOLERANCE_METERS = 0.05  # absorbs UTM <-> WGS84 float round-trip drift


def _build_hls_priority_lut() -> np.ndarray:
    """
    Max-water priority lookup table for HLS B01_WTR temporal compositing:
      5 (highest) : 1   Open Water (counts in max_clear_wsa, max_all_wsa, valid)
      4           : 2   Partial Surface Water (counts in max_all_wsa, valid)
      3           : 0   Not Water (counts in valid)
      2           : 252, 253, 254 Snow/Ice, Cloud/Shadow, Ocean (invalid)
      1 (lowest)  : 255 Fill / NoData (invalid)
    """
    lut = np.zeros(256, dtype=np.uint8)
    lut[255] = 1
    lut[252] = 2
    lut[253] = 2
    lut[254] = 2
    lut[0] = 3
    lut[2] = 4
    lut[1] = 5
    return lut


HLS_MOSAIC_PRIORITY_LUT = _build_hls_priority_lut()

# OPERA granule ID tokens:
#   OPERA_L3_DSWx-HLS_T44QKE_20260501T051200Z_20260503T112015Z_S2A_30_v1.0
MGRS_TILE_RE = re.compile(r"_(T\d{2}[A-Z]{3})_")
ISO_COMPACT_TS_RE = re.compile(r"(\d{8}T\d{6}Z)")
SENSOR_RE = re.compile(r"_\d{8}T\d{6}Z_\d{8}T\d{6}Z_([A-Z]\d[A-Z]?)_")

WGS84_GEOD = Geod(ellps="WGS84")

MAIN_OUTPUT_COLUMNS: list[str] = [
    "product",
    "datetime_utc",
    "time_diff_hours",
    "parts_joined",
    "polygon_area_sqm",
    "clear_wsa_sqm",
    "clear_wsa_pct",
    "all_wsa_sqm",
    "all_wsa_pct",
    "invalid_coverage_sqm",
    "invalid_coverage_pct",
    "valid_coverage_pct",
    "tiles_used",
    "granules_used",
    "joined_parts_detail",
    "raster_files",
    "skipped",
    "skip_reason",
]

SPLIT_PART_OUTPUT_COLUMNS: list[str] = [
    "part_id",
    "assigned_tile",
    "part_area_sqm",
    "full_polygon_area_sqm",
    "product",
    "datetime_utc",
    "processing_datetime_utc",
    "sensor",
    "tile_used",
    "granule_used",
    "clear_wsa_sqm",
    "clear_wsa_pct",
    "all_wsa_sqm",
    "all_wsa_pct",
    "invalid_coverage_sqm",
    "invalid_coverage_pct",
    "valid_coverage_pct",
    "total_pixels",
    "valid_pixels",
    "clear_water_pixels",
    "all_water_pixels",
    "raster_file",
    "skipped",
    "skip_reason",
]

HLS_MOSAIC_OUTPUT_COLUMNS: list[str] = [
    "date_range_start",
    "date_range_end",
    "product",
    "observations_used",
    "parts_total",
    "parts_with_data",
    "polygon_area_sqm",
    "max_clear_wsa_sqm",
    "max_clear_wsa_pct",
    "max_all_wsa_sqm",
    "max_all_wsa_pct",
    "invalid_coverage_sqm",
    "invalid_coverage_pct",
    "valid_coverage_pct",
    "tiles_used",
    "granules_used",
    "mosaic_raster_files",
    "skipped",
    "skip_reason",
]


@dataclass
class GranuleHit:
    granule_id: str
    collection_key: str
    mgrs_tile: str
    sensor: str
    acquisition_dt: datetime
    processing_dt: datetime
    wtr_url: str


@dataclass
class TileMetadata:
    tile_id: str
    crs: Any
    bounds: tuple[float, float, float, float]


@dataclass
class PixelMetrics:
    total_pixels: int
    valid_pixels: int
    clear_water_pixels: int
    all_water_pixels: int
    invalid_pixels: int
    fill_pixels: int
    pixel_area_sqm: float
    clear_wsa_sqm: float
    clear_wsa_pct: float
    all_wsa_sqm: float
    all_wsa_pct: float
    invalid_area_sqm: float
    invalid_pct: float
    valid_pct: float


@dataclass
class ClippedRaster:
    data: np.ndarray
    raw_data: np.ndarray
    inside_poly: np.ndarray
    pixel_area_sqm: float
    profile: dict[str, Any]
    colormap: dict[int, tuple[int, ...]] | None


@dataclass
class ObservationRecord:
    hit: GranuleHit
    metrics: PixelMetrics | None
    raster_path: str
    skipped: bool
    skip_reason: str


@dataclass
class PolygonPart:
    part_id: str
    assigned_tile: str
    geom_wgs84: BaseGeometry
    area_sqm: float


@dataclass
class JoinedComposite:
    collection_key: str
    part_records: list[tuple[PolygonPart, ObservationRecord]]
    earliest_dt: datetime
    latest_dt: datetime
    time_diff_hours: float
    clear_wsa_sqm: float
    clear_wsa_pct: float
    all_wsa_sqm: float
    all_wsa_pct: float
    invalid_area_sqm: float
    invalid_pct: float
    valid_pct: float


@dataclass
class HlsMosaicAccumulator:
    """Running max-water priority pixel mosaic for one geometry and date range."""

    data: np.ndarray
    inside_poly: np.ndarray
    pixel_area_sqm: float
    profile: dict[str, Any]
    colormap: dict[int, tuple[int, ...]] | None
    tiles_used: list[str] = field(default_factory=list)
    granules_used: list[str] = field(default_factory=list)
    observations_used: int = 0


@dataclass
class HlsMosaicResult:
    """Finalized HLS temporal mosaic metrics and metadata for one geometry and date range."""

    date_range_start: str
    date_range_end: str
    metrics: PixelMetrics
    observations_used: int
    tiles_used: list[str]
    granules_used: list[str]
    raster_path: str


def parse_iso_utc(dt_str: str | None) -> datetime | None:
    """Parse an ISO-8601 timestamp string into a timezone-aware UTC datetime."""
    if not dt_str:
        return None
    normalized = dt_str.strip()
    if normalized.endswith("Z"):
        normalized = normalized[:-1] + "+00:00"
    try:
        dt = datetime.fromisoformat(normalized)
    except ValueError:
        return None
    if dt.tzinfo is None:
        return dt.replace(tzinfo=timezone.utc)
    return dt.astimezone(timezone.utc)


def parse_date_range_bounds(start_str: str, end_str: str) -> tuple[datetime, datetime]:
    """Parse a (YYYY-MM-DD, YYYY-MM-DD) date range into inclusive UTC datetime bounds."""
    start_dt = datetime.strptime(start_str.strip(), "%Y-%m-%d").replace(tzinfo=timezone.utc)
    end_dt = datetime.strptime(end_str.strip(), "%Y-%m-%d").replace(
        hour=23, minute=59, second=59, microsecond=999999, tzinfo=timezone.utc
    )
    return start_dt, end_dt


def format_iso_utc(dt: datetime | None) -> str:
    """Format a UTC datetime as YYYY-MM-DDTHH:MM:SSZ."""
    if dt is None:
        return ""
    return dt.astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def sanitize_filename(name: str, max_len: int = 40) -> str:
    """Convert a polygon name into a safe cross-platform path component."""
    cleaned = re.sub(r"[^A-Za-z0-9_-]+", "_", str(name)).strip("_")
    if not cleaned:
        cleaned = "polygon"
    return cleaned[:max_len]


def serialize_prop_value(value: Any) -> Any:
    """Ensure GeoJSON property values serialize cleanly into CSV cells."""
    if value is None:
        return ""
    if isinstance(value, (dict, list)):
        return json.dumps(value, ensure_ascii=False)
    return value


def format_rel_path(path: Path | None, base_dir: Path) -> str:
    """Return a portable path relative to base_dir when possible."""
    if path is None:
        return ""
    try:
        return str(path.resolve().relative_to(base_dir.resolve()))
    except ValueError:
        return str(path)


def extract_polygonal(geom: BaseGeometry) -> BaseGeometry:
    """Extract only valid Polygon/MultiPolygon components from a Shapely geometry."""
    if geom.is_empty:
        return Polygon()
    geom_2d = force_2d(geom)
    if not geom_2d.is_valid:
        geom_2d = make_valid(geom_2d)

    polys: list[Polygon] = []

    def _collect(g: BaseGeometry) -> None:
        if g.is_empty:
            return
        if isinstance(g, Polygon):
            if g.area > 0:
                polys.append(g)
        elif isinstance(g, (MultiPolygon, GeometryCollection)):
            for sub in g.geoms:
                _collect(sub)

    _collect(geom_2d)
    if not polys:
        return Polygon()
    if len(polys) == 1:
        return polys[0]
    merged = unary_union(polys)
    return merged if isinstance(merged, (Polygon, MultiPolygon)) else MultiPolygon(polys)


def compute_geodesic_area_sqm(geom_wgs84: BaseGeometry) -> float:
    """Compute exact WGS84 ellipsoidal area in square meters (handles 3D coords and MultiPolygons)."""
    geom_2d = extract_polygonal(geom_wgs84)
    if geom_2d.is_empty:
        return 0.0
    polys = list(geom_2d.geoms) if isinstance(geom_2d, MultiPolygon) else [geom_2d]
    total_area = 0.0
    for poly in polys:
        oriented = orient(poly, sign=1.0)
        area, _ = WGS84_GEOD.geometry_area_perimeter(oriented)
        total_area += abs(area)
    return round(total_area, 2)


def extract_mgrs_tile(granule_id: str) -> str:
    """Extract the Sentinel-2 MGRS tile ID (e.g., T44QKE) from an OPERA granule ID."""
    match = MGRS_TILE_RE.search(granule_id)
    if match:
        return match.group(1)
    for part in granule_id.split("_"):
        if len(part) == 6 and part.startswith("T") and part[1:3].isdigit() and part[3:].isalpha():
            return part
    return "UNKNOWN"


def extract_sensor(granule_id: str) -> str:
    """Extract the satellite sensor token (e.g., S2A, S2B, L8, L9, S1A) from an OPERA granule ID."""
    match = SENSOR_RE.search(granule_id)
    if match:
        return match.group(1)
    return "UNKNOWN"


def extract_wtr_url(granule: Any) -> str | None:
    """Return the HTTPS URL for the primary _B01_WTR.tif GeoTIFF asset."""
    links = granule.data_links(access="external") or granule.data_links()
    for url in links:
        if url.lower().endswith("_b01_wtr.tif"):
            return url
    return None


def extract_acquisition_datetime(granule: Any, granule_id: str) -> datetime | None:
    """Extract UTC acquisition timestamp from CMR metadata or granule filename."""
    umm = granule.get("umm", {}) if isinstance(granule, dict) else {}
    temporal = umm.get("TemporalExtent", {}).get("RangeDateTime", {})
    begin_dt = parse_iso_utc(temporal.get("BeginningDateTime"))
    if begin_dt is not None:
        return begin_dt

    tokens = ISO_COMPACT_TS_RE.findall(granule_id)
    if tokens:
        return datetime.strptime(tokens[0], "%Y%m%dT%H%M%SZ").replace(tzinfo=timezone.utc)
    return None


def extract_processing_datetime(granule: Any, granule_id: str) -> datetime:
    """Extract OPERA production/processing UTC timestamp from CMR metadata or granule filename."""
    umm = granule.get("umm", {}) if isinstance(granule, dict) else {}

    data_granule = umm.get("DataGranule") or {}
    prod_dt = parse_iso_utc(data_granule.get("ProductionDateTime"))
    if prod_dt is not None:
        return prod_dt

    # Fallback 1: CMR ProviderDates (prefer Update > Create > Insert)
    provider_dates = umm.get("ProviderDates") or []
    by_type: dict[str, datetime] = {}
    for entry in provider_dates:
        if isinstance(entry, dict):
            parsed = parse_iso_utc(entry.get("Date"))
            if parsed is not None:
                by_type[str(entry.get("Type", "")).upper()] = parsed
    for key in ("UPDATE", "CREATE", "INSERT"):
        if key in by_type:
            return by_type[key]

    # Fallback 2: Second timestamp token in OPERA granule ID
    tokens = ISO_COMPACT_TS_RE.findall(granule_id)
    if len(tokens) >= 2:
        return datetime.strptime(tokens[1], "%Y%m%dT%H%M%SZ").replace(tzinfo=timezone.utc)

    return datetime.min.replace(tzinfo=timezone.utc)


def search_granules_for_polygon(
    geom_wgs84: BaseGeometry,
    date_ranges: list[tuple[str, str]],
    sources: list[str],
) -> list[GranuleHit]:
    """Query NASA CMR via earthaccess across one or more (from_date, to_date) windows."""
    minx, miny, maxx, maxy = force_2d(geom_wgs84).bounds
    hits: list[GranuleHit] = []
    seen_granules: set[tuple[str, str]] = set()

    for from_date, to_date in date_ranges:
        temporal_range = (f"{from_date}T00:00:00", f"{to_date}T23:59:59")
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
                dedup_key = (src, granule_id)
                if dedup_key in seen_granules:
                    continue
                wtr_url = extract_wtr_url(item)
                if not wtr_url:
                    continue
                acq_dt = extract_acquisition_datetime(item, granule_id)
                if acq_dt is None:
                    continue
                seen_granules.add(dedup_key)
                hits.append(
                    GranuleHit(
                        granule_id=granule_id,
                        collection_key=src,
                        mgrs_tile=extract_mgrs_tile(granule_id),
                        sensor=extract_sensor(granule_id),
                        acquisition_dt=acq_dt,
                        processing_dt=extract_processing_datetime(item, granule_id),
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
    """Configure GDAL /vsicurl/ for NASA Earthdata Cloud COG streaming."""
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


def inspect_tile_metadata(hits: list[GranuleHit]) -> dict[str, TileMetadata]:
    """Read CRS and bounds once per MGRS tile from the first readable granule header."""
    by_tile: dict[str, list[GranuleHit]] = {}
    for hit in hits:
        by_tile.setdefault(hit.mgrs_tile, []).append(hit)

    tile_meta: dict[str, TileMetadata] = {}
    for tile_id, tile_hits in by_tile.items():
        for sample_hit in tile_hits[:3]:
            try:
                with rasterio.open(sample_hit.wtr_url) as src:
                    tile_meta[tile_id] = TileMetadata(
                        tile_id=tile_id,
                        crs=src.crs,
                        bounds=(src.bounds.left, src.bounds.bottom, src.bounds.right, src.bounds.top),
                    )
                break
            except RasterioIOError:
                continue
    return tile_meta


def find_covering_tiles(
    geom_wgs84: BaseGeometry,
    tile_meta: dict[str, TileMetadata],
) -> list[str]:
    """
    Return all MGRS tiles whose extent completely covers geom_wgs84,
    ordered by closest tile centroid to polygon centroid.
    """
    geom_2d = extract_polygonal(geom_wgs84)
    covering: list[tuple[float, str]] = []

    for tile_id, meta in tile_meta.items():
        transformer = Transformer.from_crs("EPSG:4326", meta.crs, always_xy=True)
        geom_proj = shapely_transform(transformer.transform, geom_2d)
        tile_box = box(*meta.bounds)
        if tile_box.buffer(COVER_TOLERANCE_METERS).covers(geom_proj):
            dist_to_center = geom_proj.centroid.distance(tile_box.centroid)
            covering.append((dist_to_center, tile_id))

    covering.sort(key=lambda item: (item[0], item[1]))
    return [tile_id for _, tile_id in covering]


def partition_polygon_mece(
    geom_wgs84: BaseGeometry,
    tile_meta: dict[str, TileMetadata],
    min_part_area_sqm: float = MIN_SPLIT_PART_AREA_SQM,
) -> tuple[list[PolygonPart], float]:
    """
    Partition a multi-tile polygon into mutually exclusive, collectively exhaustive (MECE)
    disjoint parts so that each part is fully covered by at least one MGRS tile and no
    overlap strip is double-counted.

    Returns (parts, uncovered_area_sqm).
    """
    remaining = extract_polygonal(geom_wgs84)
    available_tiles = set(tile_meta.keys())
    parts: list[PolygonPart] = []

    while not remaining.is_empty and available_tiles:
        rem_area = compute_geodesic_area_sqm(remaining)
        if rem_area < min_part_area_sqm:
            remaining = Polygon()
            break

        best_tile: str | None = None
        best_part_wgs84: BaseGeometry | None = None
        best_area = 0.0

        for tile_id in sorted(available_tiles):
            meta = tile_meta[tile_id]
            to_utm = Transformer.from_crs("EPSG:4326", meta.crs, always_xy=True)
            to_wgs = Transformer.from_crs(meta.crs, "EPSG:4326", always_xy=True)

            rem_proj = shapely_transform(to_utm.transform, remaining)
            tile_box = box(*meta.bounds)
            inter_proj = extract_polygonal(rem_proj.intersection(tile_box))
            if inter_proj.is_empty:
                continue

            inter_wgs84 = extract_polygonal(shapely_transform(to_wgs.transform, inter_proj))
            inter_area = compute_geodesic_area_sqm(inter_wgs84)
            if inter_area > best_area:
                best_area = inter_area
                best_tile = tile_id
                best_part_wgs84 = inter_wgs84

        if best_tile is None or best_part_wgs84 is None or best_area < min_part_area_sqm:
            break

        parts.append(
            PolygonPart(
                part_id=f"part{len(parts) + 1}",
                assigned_tile=best_tile,
                geom_wgs84=best_part_wgs84,
                area_sqm=best_area,
            )
        )
        available_tiles.remove(best_tile)
        remaining = extract_polygonal(remaining.difference(best_part_wgs84))

    uncovered_area = compute_geodesic_area_sqm(remaining) if not remaining.is_empty else 0.0
    if uncovered_area < min_part_area_sqm:
        uncovered_area = 0.0
    return parts, uncovered_area


def cluster_by_acquisition_time(
    hits: list[GranuleHit],
    tolerance_minutes: float,
) -> list[list[GranuleHit]]:
    """Group hits whose acquisition timestamps fall within tolerance_minutes of the cluster anchor."""
    if not hits:
        return []
    tol = timedelta(minutes=tolerance_minutes)
    ordered = sorted(
        hits,
        key=lambda h: (h.acquisition_dt, -h.processing_dt.timestamp(), h.granule_id),
    )
    clusters: list[list[GranuleHit]] = [[ordered[0]]]
    for hit in ordered[1:]:
        if (hit.acquisition_dt - clusters[-1][0].acquisition_dt) <= tol:
            clusters[-1].append(hit)
        else:
            clusters.append([hit])
    return clusters


def deduplicate_reprocessed_granules(
    hits: list[GranuleHit],
    tolerance_minutes: float,
) -> list[GranuleHit]:
    """
    Rule 1 (Stage A — pre-read): For granules sharing (source, MGRS tile, sensor)
    within tolerance_minutes, keep only the granule with the latest OPERA processing time.
    """
    grouped: dict[tuple[str, str, str], list[GranuleHit]] = {}
    for hit in hits:
        grouped.setdefault((hit.collection_key, hit.mgrs_tile, hit.sensor), []).append(hit)

    survivors: list[GranuleHit] = []
    for group_hits in grouped.values():
        for cluster in cluster_by_acquisition_time(group_hits, tolerance_minutes):
            latest = max(cluster, key=lambda h: (h.processing_dt, h.granule_id))
            survivors.append(latest)

    survivors.sort(key=lambda h: (h.acquisition_dt, h.collection_key, h.granule_id))
    return survivors


def compute_pixel_metrics(
    poly_values: np.ndarray,
    pixel_area_sqm: float,
    collection_key: str,
) -> PixelMetrics:
    """
    Compute clear water, all water, and valid/invalid coverage metrics from masked B01_WTR pixels.
    All percentages are computed relative to total polygon pixels.
    """
    total_pixels = int(poly_values.size)
    if total_pixels == 0:
        return PixelMetrics(
            total_pixels=0,
            valid_pixels=0,
            clear_water_pixels=0,
            all_water_pixels=0,
            invalid_pixels=0,
            fill_pixels=0,
            pixel_area_sqm=pixel_area_sqm,
            clear_wsa_sqm=0.0,
            clear_wsa_pct=0.0,
            all_wsa_sqm=0.0,
            all_wsa_pct=0.0,
            invalid_area_sqm=0.0,
            invalid_pct=100.0,
            valid_pct=0.0,
        )

    rules = CLASS_RULES[collection_key]
    clear_water_pixels = int(np.count_nonzero(np.isin(poly_values, rules["clear_water"])))
    all_water_pixels = int(np.count_nonzero(np.isin(poly_values, rules["all_water"])))
    valid_pixels = int(np.count_nonzero(np.isin(poly_values, rules["valid"])))
    invalid_pixels = total_pixels - valid_pixels
    fill_pixels = int(np.count_nonzero(poly_values == FILL_VALUE))

    clear_wsa_sqm = round(clear_water_pixels * pixel_area_sqm, 2)
    clear_wsa_pct = round((clear_water_pixels / total_pixels) * 100.0, 2)
    all_wsa_sqm = round(all_water_pixels * pixel_area_sqm, 2)
    all_wsa_pct = round((all_water_pixels / total_pixels) * 100.0, 2)
    invalid_area_sqm = round(invalid_pixels * pixel_area_sqm, 2)
    invalid_pct = round((invalid_pixels / total_pixels) * 100.0, 2)
    valid_pct = round((valid_pixels / total_pixels) * 100.0, 2)

    return PixelMetrics(
        total_pixels=total_pixels,
        valid_pixels=valid_pixels,
        clear_water_pixels=clear_water_pixels,
        all_water_pixels=all_water_pixels,
        invalid_pixels=invalid_pixels,
        fill_pixels=fill_pixels,
        pixel_area_sqm=pixel_area_sqm,
        clear_wsa_sqm=clear_wsa_sqm,
        clear_wsa_pct=clear_wsa_pct,
        all_wsa_sqm=all_wsa_sqm,
        all_wsa_pct=all_wsa_pct,
        invalid_area_sqm=invalid_area_sqm,
        invalid_pct=invalid_pct,
        valid_pct=valid_pct,
    )


def analyze_polygon_on_granule(
    geom_wgs84: BaseGeometry,
    wtr_url: str,
    collection_key: str,
    capture_raster: bool = False,
) -> tuple[PixelMetrics, ClippedRaster | None]:
    """
    Stream only the polygon bounding window from a remote _B01_WTR.tif COG,
    compute metrics, and optionally return the polygon-masked clipped raster.
    """
    geom_2d = extract_polygonal(geom_wgs84)

    with rasterio.open(wtr_url) as src:
        transformer = Transformer.from_crs("EPSG:4326", src.crs, always_xy=True)
        geom_proj = shapely_transform(transformer.transform, geom_2d)

        raw_win = from_bounds(*geom_proj.bounds, transform=src.transform)
        col_off = max(0, math.floor(raw_win.col_off))
        row_off = max(0, math.floor(raw_win.row_off))
        col_end = min(src.width, math.ceil(raw_win.col_off + raw_win.width))
        row_end = min(src.height, math.ceil(raw_win.row_off + raw_win.height))
        window = Window(col_off, row_off, max(0, col_end - col_off), max(0, row_end - row_off))

        pixel_area_sqm = abs(src.transform.a * src.transform.e)
        if window.width <= 0 or window.height <= 0:
            return compute_pixel_metrics(np.array([], dtype=np.uint8), pixel_area_sqm, collection_key), None

        data = src.read(1, window=window)
        win_transform = src.window_transform(window)

        inside_poly = geometry_mask(
            [geom_proj],
            out_shape=data.shape,
            transform=win_transform,
            invert=True,
            all_touched=False,
        )

        # Fallback for very narrow/small polygons that miss 30 m pixel centers
        if not np.any(inside_poly):
            inside_poly = geometry_mask(
                [geom_proj],
                out_shape=data.shape,
                transform=win_transform,
                invert=True,
                all_touched=True,
            )

        poly_values = data[inside_poly]
        metrics = compute_pixel_metrics(poly_values, pixel_area_sqm, collection_key)

        clipped: ClippedRaster | None = None
        if capture_raster:
            nodata_val = int(src.nodata) if src.nodata is not None else FILL_VALUE
            masked_data = np.where(inside_poly, data, nodata_val).astype(data.dtype, copy=False)

            profile = src.profile.copy()
            profile.pop("blockxsize", None)
            profile.pop("blockysize", None)
            profile.update(
                driver="GTiff",
                height=masked_data.shape[0],
                width=masked_data.shape[1],
                count=1,
                dtype=masked_data.dtype,
                crs=src.crs,
                transform=win_transform,
                nodata=nodata_val,
                compress="DEFLATE",
                tiled=False,
            )
            try:
                colormap = src.colormap(1)
            except ValueError:
                colormap = None
            clipped = ClippedRaster(
                data=masked_data,
                raw_data=data,
                inside_poly=inside_poly,
                pixel_area_sqm=pixel_area_sqm,
                profile=profile,
                colormap=colormap,
            )

        return metrics, clipped


def save_clipped_raster(clipped: ClippedRaster, out_path: Path) -> None:
    """Write a polygon-masked clipped GeoTIFF preserving CRS and OPERA colormap."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(out_path, "w", **clipped.profile) as dst:
        dst.write(clipped.data, 1)
        if clipped.colormap:
            dst.write_colormap(1, clipped.colormap)


def update_hls_mosaic_accumulator(
    acc: HlsMosaicAccumulator | None,
    hit: GranuleHit,
    clipped: ClippedRaster,
) -> HlsMosaicAccumulator:
    """
    Update (or initialize) a running HLS temporal mosaic accumulator using max-water priority:
      1 (Open Water) > 2 (Partial Surface Water) > 0 (Not Water) > 252/253/254 (Invalid) > 255 (Fill).

    If an incoming observation comes from an alternate overlapping MGRS tile with a different
    CRS, transform, or grid shape, it is nearest-neighbor reprojected onto the accumulator grid
    before compositing.
    """
    incoming_raw = clipped.raw_data.astype(np.uint8, copy=False)

    if acc is None:
        init_data = np.where(clipped.inside_poly, incoming_raw, FILL_VALUE).astype(np.uint8, copy=True)
        mosaic_profile = clipped.profile.copy()
        mosaic_profile.update(dtype="uint8", nodata=FILL_VALUE)
        return HlsMosaicAccumulator(
            data=init_data,
            inside_poly=clipped.inside_poly.copy(),
            pixel_area_sqm=clipped.pixel_area_sqm,
            profile=mosaic_profile,
            colormap=clipped.colormap,
            tiles_used=[hit.mgrs_tile],
            granules_used=[hit.granule_id],
            observations_used=1,
        )

    if (
        clipped.profile["crs"] == acc.profile["crs"]
        and clipped.profile["transform"] == acc.profile["transform"]
        and incoming_raw.shape == acc.data.shape
    ):
        aligned = np.where(acc.inside_poly, incoming_raw, FILL_VALUE)
    else:
        aligned = np.full(acc.data.shape, FILL_VALUE, dtype=np.uint8)
        reproject(
            source=incoming_raw,
            destination=aligned,
            src_transform=clipped.profile["transform"],
            src_crs=clipped.profile["crs"],
            dst_transform=acc.profile["transform"],
            dst_crs=acc.profile["crs"],
            src_nodata=FILL_VALUE,
            dst_nodata=FILL_VALUE,
            resampling=Resampling.nearest,
        )
        aligned = np.where(acc.inside_poly, aligned, FILL_VALUE)

    update_mask = acc.inside_poly & (
        HLS_MOSAIC_PRIORITY_LUT[aligned] > HLS_MOSAIC_PRIORITY_LUT[acc.data]
    )
    acc.data = np.where(update_mask, aligned, acc.data)

    if acc.colormap is None and clipped.colormap is not None:
        acc.colormap = clipped.colormap
    if hit.mgrs_tile not in acc.tiles_used:
        acc.tiles_used.append(hit.mgrs_tile)
    acc.granules_used.append(hit.granule_id)
    acc.observations_used += 1
    return acc


def finalize_hls_mosaic(
    acc: HlsMosaicAccumulator,
    start_str: str,
    end_str: str,
    download_rasters: bool,
    mosaic_raster_path: Path | None,
    output_base_dir: Path,
    stats: dict[str, Any],
) -> HlsMosaicResult:
    """Compute final post-mosaic metrics and optionally write the mosaic GeoTIFF."""
    poly_values = acc.data[acc.inside_poly]
    metrics = compute_pixel_metrics(poly_values, acc.pixel_area_sqm, "hls")

    saved_path_str = ""
    if download_rasters and mosaic_raster_path is not None:
        mosaic_clipped = ClippedRaster(
            data=acc.data,
            raw_data=acc.data,
            inside_poly=acc.inside_poly,
            pixel_area_sqm=acc.pixel_area_sqm,
            profile=acc.profile,
            colormap=acc.colormap,
        )
        save_clipped_raster(mosaic_clipped, mosaic_raster_path)
        stats["mosaic_rasters_saved"] += 1
        saved_path_str = format_rel_path(mosaic_raster_path, output_base_dir)

    return HlsMosaicResult(
        date_range_start=start_str,
        date_range_end=end_str,
        metrics=metrics,
        observations_used=acc.observations_used,
        tiles_used=list(acc.tiles_used),
        granules_used=list(acc.granules_used),
        raster_path=saved_path_str,
    )


def build_mosaic_filename(prefix: str, start_str: str, end_str: str, range_idx: int, has_duplicate_ranges: bool) -> str:
    """Build a deterministic filename for a per-date-range HLS temporal mosaic GeoTIFF."""
    suffix = f"_r{range_idx + 1}" if has_duplicate_ranges else ""
    return f"{prefix}_hls_mosaic_{start_str}_to_{end_str}{suffix}.tif"


def run_single_geometry_pipeline(
    geom_wgs84: BaseGeometry,
    all_hits: list[GranuleHit],
    covering_tiles: list[str],
    date_ranges: list[tuple[str, str]],
    dedup_tolerance_minutes: float,
    download_rasters: bool,
    raster_dir: Path | None,
    mosaic_file_prefix: str,
    build_hls_mosaics: bool,
    output_base_dir: Path,
    stats: dict[str, Any],
    label: str,
    progress_callback: Callable[[str], None] | None = None,
) -> tuple[list[ObservationRecord], dict[int, HlsMosaicResult]]:
    """
    Core Rule 1 + Rule 2 pipeline for any geometry fully covered by >= 1 MGRS tile:
      - Considers granules from ALL covering tiles (overlap-zone boost).
      - Rule 1 (Stage A): Deduplicates same (source, tile, sensor) within +/- tolerance
        by latest OPERA processing time before streaming COGs.
      - Rule 2 (Stage B): Deduplicates same-source granules across covering tiles and
        sensors within +/- tolerance:
          * Across covering tiles of the same sensor, prefers closest tile center and
            only falls back to alternate covering tiles if a read error or swath-edge
            NoData fill (255) occurs.
          * Across sensors (e.g., Landsat vs Sentinel-2 within 5 min), prefers higher
            valid coverage (lowest invalid_pct), breaking ties by latest processing time.
      - Optional HLS temporal mosaic: composites all winning HLS observations per date
        range using max-water priority without extra remote COG reads.
    """
    tile_rank = {tile_id: rank for rank, tile_id in enumerate(covering_tiles)}
    covering_hits = [h for h in all_hits if h.mgrs_tile in tile_rank]
    if not covering_hits:
        return [], {}

    stage_a_hits = deduplicate_reprocessed_granules(covering_hits, dedup_tolerance_minutes)

    parsed_ranges = [
        (dr_idx, start_str, end_str, *parse_date_range_bounds(start_str, end_str))
        for dr_idx, (start_str, end_str) in enumerate(date_ranges)
    ]
    has_duplicate_ranges = len(set(date_ranges)) < len(date_ranges)
    hls_accumulators: dict[int, HlsMosaicAccumulator] = {}

    by_source: dict[str, list[GranuleHit]] = {}
    for hit in stage_a_hits:
        by_source.setdefault(hit.collection_key, []).append(hit)

    observations: list[ObservationRecord] = []

    for collection_key, src_hits in by_source.items():
        capture_this_source = download_rasters or (build_hls_mosaics and collection_key == "hls")

        for cluster in cluster_by_acquisition_time(src_hits, dedup_tolerance_minutes):
            # Sub-group by sensor so same-pass cross-tile overlap is resolved before
            # comparing distinct sensors (e.g., S2 vs L8/L9) within the 5-min window.
            by_sensor: dict[str, list[GranuleHit]] = {}
            for hit in cluster:
                by_sensor.setdefault(hit.sensor, []).append(hit)

            sensor_winners: list[tuple[GranuleHit, PixelMetrics, ClippedRaster | None]] = []
            read_error_fallback: GranuleHit | None = None

            for sensor_hits in by_sensor.values():
                ranked = sorted(
                    sensor_hits,
                    key=lambda h: (tile_rank[h.mgrs_tile], -h.processing_dt.timestamp(), h.granule_id),
                )
                if read_error_fallback is None:
                    read_error_fallback = ranked[0]

                best_for_sensor: tuple[GranuleHit, PixelMetrics, ClippedRaster | None] | None = None
                for cand in ranked:
                    try:
                        metrics, clipped = analyze_polygon_on_granule(
                            geom_wgs84,
                            cand.wtr_url,
                            cand.collection_key,
                            capture_raster=capture_this_source,
                        )
                    except RasterioIOError as exc:
                        stats["granule_read_errors"] += 1
                        if progress_callback:
                            progress_callback(
                                f"  [red]Warning: failed reading {cand.granule_id} ({exc})[/red]"
                            )
                        continue

                    if best_for_sensor is None:
                        best_for_sensor = (cand, metrics, clipped)
                    else:
                        prev_hit, prev_m, _ = best_for_sensor
                        cand_key = (
                            metrics.invalid_pct,
                            metrics.fill_pixels,
                            tile_rank[cand.mgrs_tile],
                            -cand.processing_dt.timestamp(),
                        )
                        prev_key = (
                            prev_m.invalid_pct,
                            prev_m.fill_pixels,
                            tile_rank[prev_hit.mgrs_tile],
                            -prev_hit.processing_dt.timestamp(),
                        )
                        if cand_key < prev_key:
                            best_for_sensor = (cand, metrics, clipped)

                    # No swath-edge NoData fill -> no need to stream alternate covering tiles
                    if metrics.fill_pixels == 0:
                        break

                if best_for_sensor is not None:
                    sensor_winners.append(best_for_sensor)

            if not sensor_winners:
                assert read_error_fallback is not None
                observations.append(
                    ObservationRecord(
                        hit=read_error_fallback,
                        metrics=None,
                        raster_path="",
                        skipped=True,
                        skip_reason="read_error",
                    )
                )
                continue

            # Resolve across sensors (if e.g. Landsat & Sentinel-2 fell in the same 5-min window):
            # prefer higher valid coverage (lowest invalid_pct), then latest processing time,
            # then closest tile center.
            winner_hit, winner_metrics, winner_clipped = min(
                sensor_winners,
                key=lambda item: (
                    item[1].invalid_pct,
                    -item[0].processing_dt.timestamp(),
                    tile_rank[item[0].mgrs_tile],
                    item[0].granule_id,
                ),
            )

            saved_path_str = ""
            if download_rasters and winner_clipped is not None and raster_dir is not None:
                raster_out = raster_dir / f"{winner_hit.granule_id}.tif"
                save_clipped_raster(winner_clipped, raster_out)
                stats["rasters_saved"] += 1
                saved_path_str = format_rel_path(raster_out, output_base_dir)

            if (
                build_hls_mosaics
                and collection_key == "hls"
                and winner_clipped is not None
                and winner_metrics.total_pixels > 0
            ):
                for dr_idx, _start_str, _end_str, start_dt, end_dt in parsed_ranges:
                    if start_dt <= winner_hit.acquisition_dt <= end_dt:
                        hls_accumulators[dr_idx] = update_hls_mosaic_accumulator(
                            hls_accumulators.get(dr_idx),
                            winner_hit,
                            winner_clipped,
                        )

            if progress_callback:
                progress_callback(
                    f"  -> {label} | {PRODUCT_LABELS[collection_key]} | "
                    f"{format_iso_utc(winner_hit.acquisition_dt)} | {winner_hit.mgrs_tile} | "
                    f"valid={winner_metrics.valid_pct:.1f}% | "
                    f"clear_wsa={winner_metrics.clear_wsa_pct:.1f}% | "
                    f"all_wsa={winner_metrics.all_wsa_pct:.1f}%"
                )

            observations.append(
                ObservationRecord(
                    hit=winner_hit,
                    metrics=winner_metrics,
                    raster_path=saved_path_str,
                    skipped=False,
                    skip_reason="",
                )
            )

    observations.sort(key=lambda r: (r.hit.acquisition_dt, r.hit.collection_key, r.hit.granule_id))

    hls_mosaic_results: dict[int, HlsMosaicResult] = {}
    if build_hls_mosaics:
        mosaic_dir = (raster_dir / "mosaics") if (download_rasters and raster_dir is not None) else None
        for dr_idx, start_str, end_str, _start_dt, _end_dt in parsed_ranges:
            acc = hls_accumulators.get(dr_idx)
            if acc is None:
                continue
            mosaic_out = (
                mosaic_dir
                / build_mosaic_filename(mosaic_file_prefix, start_str, end_str, dr_idx, has_duplicate_ranges)
                if mosaic_dir is not None
                else None
            )
            hls_mosaic_results[dr_idx] = finalize_hls_mosaic(
                acc=acc,
                start_str=start_str,
                end_str=end_str,
                download_rasters=download_rasters,
                mosaic_raster_path=mosaic_out,
                output_base_dir=output_base_dir,
                stats=stats,
            )

    return observations, hls_mosaic_results


def join_split_part_observations(
    parts: list[PolygonPart],
    part_observations: dict[str, list[ObservationRecord]],
    join_tolerance_days: float,
) -> list[JoinedComposite]:
    """
    Rule 3 post-processing join across split polygon parts:
      - Joins strictly within the same product (DSWx-HLS with DSWx-HLS, DSWx-S1 with DSWx-S1).
      - Excludes failed reads and 100% invalid/NoData part observations before matching.
      - Finds all k-part combinations whose time spread (max_dt - min_dt) <= join_tolerance_days.
      - Ranks combinations by HIGHEST combined valid coverage first, then SMALLEST time_diff,
        and greedily locks 1-to-1 matches so no part observation is reused twice.
    """
    tol = timedelta(days=join_tolerance_days)
    num_parts = len(parts)
    if num_parts < 2:
        return []

    composites: list[JoinedComposite] = []

    for collection_key in ("hls", "s1"):
        per_part_valid: list[list[ObservationRecord]] = []
        missing_part = False
        for part in parts:
            valid_obs = [
                obs
                for obs in part_observations.get(part.part_id, [])
                if obs.hit.collection_key == collection_key
                and not obs.skipped
                and obs.metrics is not None
                and obs.metrics.valid_pixels > 0
            ]
            valid_obs.sort(key=lambda r: (r.hit.acquisition_dt, r.hit.granule_id))
            if not valid_obs:
                missing_part = True
                break
            per_part_valid.append(valid_obs)

        if missing_part:
            continue

        part_dts: list[list[datetime]] = [
            [obs.hit.acquisition_dt for obs in obs_list] for obs_list in per_part_valid
        ]

        # Enumerate all valid k-tuples using exact sliding-window binary search:
        # for running [cur_min, cur_max], any next timestamp t in [cur_max - tol, cur_min + tol]
        # preserves max(cur_max, t) - min(cur_min, t) <= tol.
        candidates: list[tuple[float, float, datetime, tuple[str, ...], tuple[int, ...], datetime, datetime]] = []

        def _search(
            depth: int,
            chosen_idxs: list[int],
            cur_min: datetime,
            cur_max: datetime,
        ) -> None:
            if depth == num_parts:
                chosen_obs = [per_part_valid[i][idx] for i, idx in enumerate(chosen_idxs)]
                total_px_area = sum(
                    obs.metrics.total_pixels * obs.metrics.pixel_area_sqm
                    for obs in chosen_obs
                    if obs.metrics is not None
                )
                valid_px_area = sum(
                    obs.metrics.valid_pixels * obs.metrics.pixel_area_sqm
                    for obs in chosen_obs
                    if obs.metrics is not None
                )
                valid_pct = (valid_px_area / total_px_area * 100.0) if total_px_area > 0 else 0.0
                invalid_pct = 100.0 - valid_pct
                time_diff_sec = (cur_max - cur_min).total_seconds()
                granule_tiebreak = tuple(obs.hit.granule_id for obs in chosen_obs)
                candidates.append(
                    (
                        round(invalid_pct, 6),  # Primary: highest valid coverage (lowest invalid_pct)
                        time_diff_sec,  # Secondary: smallest time difference
                        cur_min,  # Tertiary: chronological
                        granule_tiebreak,
                        tuple(chosen_idxs),
                        cur_min,
                        cur_max,
                    )
                )
                return

            dts = part_dts[depth]
            lo = bisect.bisect_left(dts, cur_max - tol)
            hi = bisect.bisect_right(dts, cur_min + tol)
            for idx in range(lo, hi):
                t = dts[idx]
                chosen_idxs.append(idx)
                _search(depth + 1, chosen_idxs, min(cur_min, t), max(cur_max, t))
                chosen_idxs.pop()

        for i0, t0 in enumerate(part_dts[0]):
            _search(1, [i0], t0, t0)

        # Sort by highest valid coverage first, then smallest time_diff
        candidates.sort(key=lambda item: (item[0], item[1], item[2], item[3]))

        used_per_part: list[set[int]] = [set() for _ in range(num_parts)]
        for _, time_diff_sec, _, _, idxs, earliest_dt, latest_dt in candidates:
            if any(idx in used_per_part[p_i] for p_i, idx in enumerate(idxs)):
                continue

            for p_i, idx in enumerate(idxs):
                used_per_part[p_i].add(idx)

            matched_pairs: list[tuple[PolygonPart, ObservationRecord]] = [
                (parts[p_i], per_part_valid[p_i][idx]) for p_i, idx in enumerate(idxs)
            ]

            clear_wsa_sum = round(
                sum(obs.metrics.clear_wsa_sqm for _, obs in matched_pairs if obs.metrics is not None),
                2,
            )
            all_wsa_sum = round(
                sum(obs.metrics.all_wsa_sqm for _, obs in matched_pairs if obs.metrics is not None),
                2,
            )
            invalid_sum = round(
                sum(obs.metrics.invalid_area_sqm for _, obs in matched_pairs if obs.metrics is not None),
                2,
            )
            total_px_area = sum(
                obs.metrics.total_pixels * obs.metrics.pixel_area_sqm
                for _, obs in matched_pairs
                if obs.metrics is not None
            )
            clear_px_area = sum(
                obs.metrics.clear_water_pixels * obs.metrics.pixel_area_sqm
                for _, obs in matched_pairs
                if obs.metrics is not None
            )
            all_px_area = sum(
                obs.metrics.all_water_pixels * obs.metrics.pixel_area_sqm
                for _, obs in matched_pairs
                if obs.metrics is not None
            )
            valid_px_area = sum(
                obs.metrics.valid_pixels * obs.metrics.pixel_area_sqm
                for _, obs in matched_pairs
                if obs.metrics is not None
            )
            invalid_px_area = total_px_area - valid_px_area
            clear_wsa_pct = round((clear_px_area / total_px_area) * 100.0, 2) if total_px_area > 0 else 0.0
            all_wsa_pct = round((all_px_area / total_px_area) * 100.0, 2) if total_px_area > 0 else 0.0
            valid_pct = round((valid_px_area / total_px_area) * 100.0, 2) if total_px_area > 0 else 0.0
            invalid_pct = round((invalid_px_area / total_px_area) * 100.0, 2) if total_px_area > 0 else 100.0

            composites.append(
                JoinedComposite(
                    collection_key=collection_key,
                    part_records=matched_pairs,
                    earliest_dt=earliest_dt,
                    latest_dt=latest_dt,
                    time_diff_hours=round(time_diff_sec / 3600.0, 2),
                    clear_wsa_sqm=clear_wsa_sum,
                    clear_wsa_pct=clear_wsa_pct,
                    all_wsa_sqm=all_wsa_sum,
                    all_wsa_pct=all_wsa_pct,
                    invalid_area_sqm=invalid_sum,
                    invalid_pct=invalid_pct,
                    valid_pct=valid_pct,
                )
            )

    composites.sort(key=lambda c: (c.earliest_dt, c.collection_key))
    return composites


def build_skipped_hls_mosaic_rows(
    base_mosaic: dict[str, Any],
    date_ranges: list[tuple[str, str]],
    area_sqm: float,
    parts_total: int,
    skip_reason: str,
    tiles_used: str = "",
) -> list[dict[str, Any]]:
    """Create one skipped HLS mosaic CSV row per requested date range."""
    rows: list[dict[str, Any]] = []
    for start_str, end_str in date_ranges:
        rows.append(
            {
                **base_mosaic,
                "date_range_start": start_str,
                "date_range_end": end_str,
                "product": HLS_MOSAIC_PRODUCT_LABEL,
                "observations_used": 0,
                "parts_total": parts_total,
                "parts_with_data": 0,
                "polygon_area_sqm": area_sqm,
                "max_clear_wsa_sqm": "",
                "max_clear_wsa_pct": "",
                "max_all_wsa_sqm": "",
                "max_all_wsa_pct": "",
                "invalid_coverage_sqm": "",
                "invalid_coverage_pct": "",
                "valid_coverage_pct": "",
                "tiles_used": tiles_used,
                "granules_used": "",
                "mosaic_raster_files": "",
                "skipped": "true",
                "skip_reason": skip_reason,
            }
        )
    return rows


def aggregate_split_part_hls_mosaics(
    base_mosaic: dict[str, Any],
    poly_name: str,
    area_sqm: float,
    date_ranges: list[tuple[str, str]],
    parts: list[PolygonPart],
    part_mosaics: dict[str, dict[int, HlsMosaicResult]],
    progress_callback: Callable[[str], None] | None = None,
) -> list[dict[str, Any]]:
    """
    Aggregate per-part HLS temporal mosaics into one whole-polygon mosaic row per date range.
    If a split part has no HLS observations in a date range, its geodesic area is treated
    as unobserved/invalid in the combined total.
    """
    rows: list[dict[str, Any]] = []
    parts_total = len(parts)

    for dr_idx, (start_str, end_str) in enumerate(date_ranges):
        part_results: list[tuple[PolygonPart, HlsMosaicResult | None]] = [
            (part, part_mosaics.get(part.part_id, {}).get(dr_idx)) for part in parts
        ]
        present = [(part, res) for part, res in part_results if res is not None]

        if not present:
            rows.append(
                {
                    **base_mosaic,
                    "date_range_start": start_str,
                    "date_range_end": end_str,
                    "product": HLS_MOSAIC_PRODUCT_LABEL,
                    "observations_used": 0,
                    "parts_total": parts_total,
                    "parts_with_data": 0,
                    "polygon_area_sqm": area_sqm,
                    "max_clear_wsa_sqm": "",
                    "max_clear_wsa_pct": "",
                    "max_all_wsa_sqm": "",
                    "max_all_wsa_pct": "",
                    "invalid_coverage_sqm": "",
                    "invalid_coverage_pct": "",
                    "valid_coverage_pct": "",
                    "tiles_used": "; ".join(p.assigned_tile for p in parts),
                    "granules_used": "",
                    "mosaic_raster_files": "",
                    "skipped": "true",
                    "skip_reason": "no_hls_granules",
                }
            )
            if progress_callback:
                progress_callback(
                    f"  [yellow]=> HLS Mosaic '{poly_name}' | {start_str} -> {end_str} | "
                    f"no HLS observations[/yellow]"
                )
            continue

        total_area_px = 0.0
        clear_area_px = 0.0
        all_area_px = 0.0
        valid_area_px = 0.0
        invalid_area_px = 0.0
        obs_used_total = 0
        tiles_order: list[str] = []
        granules_order: list[str] = []
        rasters_order: list[str] = []

        for part, res in part_results:
            if res is None:
                # Part had zero HLS passes in this date range -> fully invalid/unobserved
                total_area_px += part.area_sqm
                invalid_area_px += part.area_sqm
                continue

            m = res.metrics
            part_total_px_area = m.total_pixels * m.pixel_area_sqm
            total_area_px += part_total_px_area
            clear_area_px += m.clear_water_pixels * m.pixel_area_sqm
            all_area_px += m.all_water_pixels * m.pixel_area_sqm
            valid_area_px += m.valid_pixels * m.pixel_area_sqm
            invalid_area_px += m.invalid_pixels * m.pixel_area_sqm
            obs_used_total += res.observations_used

            for t in res.tiles_used:
                if t not in tiles_order:
                    tiles_order.append(t)
            for g in res.granules_used:
                if g not in granules_order:
                    granules_order.append(g)
            if res.raster_path:
                rasters_order.append(res.raster_path)

        max_clear_sqm = round(clear_area_px, 2)
        max_all_sqm = round(all_area_px, 2)
        invalid_sqm = round(invalid_area_px, 2)

        if total_area_px > 0:
            max_clear_pct = round((clear_area_px / total_area_px) * 100.0, 2)
            max_all_pct = round((all_area_px / total_area_px) * 100.0, 2)
            valid_pct = round((valid_area_px / total_area_px) * 100.0, 2)
            invalid_pct = round((invalid_area_px / total_area_px) * 100.0, 2)
        else:
            max_clear_pct = 0.0
            max_all_pct = 0.0
            valid_pct = 0.0
            invalid_pct = 100.0

        rows.append(
            {
                **base_mosaic,
                "date_range_start": start_str,
                "date_range_end": end_str,
                "product": HLS_MOSAIC_PRODUCT_LABEL,
                "observations_used": obs_used_total,
                "parts_total": parts_total,
                "parts_with_data": len(present),
                "polygon_area_sqm": area_sqm,
                "max_clear_wsa_sqm": max_clear_sqm,
                "max_clear_wsa_pct": max_clear_pct,
                "max_all_wsa_sqm": max_all_sqm,
                "max_all_wsa_pct": max_all_pct,
                "invalid_coverage_sqm": invalid_sqm,
                "invalid_coverage_pct": invalid_pct,
                "valid_coverage_pct": valid_pct,
                "tiles_used": "; ".join(tiles_order),
                "granules_used": "; ".join(granules_order),
                "mosaic_raster_files": "; ".join(rasters_order),
                "skipped": "false",
                "skip_reason": "",
            }
        )

        if progress_callback:
            progress_callback(
                f"  [blue]=> HLS Mosaic '{poly_name}' | {start_str} -> {end_str} | "
                f"parts={len(present)}/{parts_total} | obs={obs_used_total} | "
                f"valid={valid_pct:.1f}% | invalid={invalid_pct:.1f}% | "
                f"max_clear_wsa={max_clear_pct:.1f}% | max_all_wsa={max_all_pct:.1f}%[/blue]"
            )

    return rows


def build_base_props(raw_props: dict[str, Any], poly_name: str, reserved_cols: set[str]) -> dict[str, Any]:
    """Preserve user properties cleanly while preventing collisions with output columns."""
    clean: dict[str, Any] = {"name": poly_name}
    for k, v in raw_props.items():
        if k == "name" or k in reserved_cols:
            continue
        clean[k] = serialize_prop_value(v)
    return clean


def write_csv_rows(csv_path: Path, rows: list[dict[str, Any]], user_prop_keys: list[str], fixed_cols: list[str]) -> None:
    """Write rows to CSV with deterministic column ordering."""
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = user_prop_keys + fixed_cols
    with csv_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: ("" if row.get(k) is None else row.get(k)) for k in fieldnames})


def format_joined_parts_detail(part_records: list[tuple[PolygonPart, ObservationRecord]]) -> str:
    """Build an auditable summary of every split part and granule joined into a composite row."""
    segments: list[str] = []
    for part, obs in part_records:
        m = obs.metrics
        clear_str = f"{m.clear_wsa_sqm:.2f}" if m is not None else "NA"
        all_str = f"{m.all_wsa_sqm:.2f}" if m is not None else "NA"
        valid_str = f"{m.valid_pct:.2f}%" if m is not None else "NA"
        segments.append(
            f"{part.part_id}[tile={obs.hit.mgrs_tile}|dt={format_iso_utc(obs.hit.acquisition_dt)}|"
            f"granule={obs.hit.granule_id}|clear_wsa_sqm={clear_str}|all_wsa_sqm={all_str}|valid={valid_str}]"
        )
    return "; ".join(segments)


def process_geojson(
    input_path: Path,
    output_path: Path,
    date_ranges: list[tuple[str, str]],
    sources: list[str],
    dedup_tolerance_minutes: float = DEFAULT_DEDUP_TOLERANCE_MINUTES,
    join_tolerance_days: float = DEFAULT_JOIN_TOLERANCE_DAYS,
    download_rasters: bool = False,
    raster_dir: Path | None = None,
    progress_callback: Callable[[str], None] | None = None,
) -> dict[str, Any]:
    """
    Process all polygons in input_path (GeoJSON FeatureCollection) across one or more
    date_ranges and write combined CSV output. When 'hls' is included, also writes a
    per-date-range HLS temporal mosaic summary CSV (<output_stem>_hls_mosaic.csv).
    For polygons spanning multiple MGRS tiles, additionally writes one CSV per split
    part and one dedicated joined CSV under <output_stem>_splits/.
    """
    if not date_ranges:
        raise ValueError("At least one (from_date, to_date) date range must be provided.")

    with input_path.open("r", encoding="utf-8") as f:
        fc = json.load(f)

    if fc.get("type") != "FeatureCollection" or not isinstance(fc.get("features"), list):
        raise ValueError("Input file must be a valid GeoJSON FeatureCollection.")

    features = [feat for feat in fc["features"] if feat.get("geometry")]

    auth = earthaccess.login(persist=True)
    if not auth.authenticated:
        raise RuntimeError(
            "NASA Earthdata Login authentication failed. "
            "Register or verify your credentials at https://urs.earthdata.nasa.gov/."
        )

    hls_enabled = "hls" in sources
    output_base_dir = output_path.parent
    hls_mosaic_output_path = output_base_dir / f"{output_path.stem}_hls_mosaic.csv"
    splits_root_dir = output_base_dir / f"{output_path.stem}_splits"
    resolved_raster_root = (
        raster_dir if raster_dir is not None else output_base_dir / f"{output_path.stem}_rasters"
    )

    reserved_main = set(MAIN_OUTPUT_COLUMNS)
    reserved_split = set(SPLIT_PART_OUTPUT_COLUMNS)
    reserved_mosaic = set(HLS_MOSAIC_OUTPUT_COLUMNS)

    # Collect union of user property keys in first-seen order
    user_prop_keys_main: list[str] = ["name"]
    user_prop_keys_split: list[str] = ["name"]
    user_prop_keys_mosaic: list[str] = ["name"]
    for feature in features:
        props = feature.get("properties") or {}
        for k in props:
            if k != "name" and k not in reserved_main and k not in user_prop_keys_main:
                user_prop_keys_main.append(k)
            if k != "name" and k not in reserved_split and k not in user_prop_keys_split:
                user_prop_keys_split.append(k)
            if k != "name" and k not in reserved_mosaic and k not in user_prop_keys_mosaic:
                user_prop_keys_mosaic.append(k)

    main_rows: list[dict[str, Any]] = []
    hls_mosaic_rows: list[dict[str, Any]] = []
    split_files_written: list[str] = []
    used_slugs: dict[str, int] = {}

    stats: dict[str, Any] = {
        "polygons_total": len(features),
        "polygons_single_or_overlap": 0,
        "polygons_split": 0,
        "polygons_no_data": 0,
        "polygons_incomplete_coverage": 0,
        "polygons_no_valid_join": 0,
        "granule_read_errors": 0,
        "records_emitted": 0,
        "hls_mosaic_rows_emitted": 0,
        "rasters_saved": 0,
        "mosaic_rasters_saved": 0,
        "split_files_written": split_files_written,
        "hls_mosaic_csv": str(hls_mosaic_output_path) if hls_enabled else "",
        "raster_root_dir": str(resolved_raster_root) if download_rasters else "",
    }

    with tempfile.TemporaryDirectory(prefix="opera_dswx_") as tmp_dir_str:
        gdal_env = build_gdal_env_options(Path(tmp_dir_str))

        with rasterio.Env(**gdal_env):
            for idx, feature in enumerate(features, start=1):
                raw_props = feature.get("properties") or {}
                poly_name = str(raw_props.get("name") or f"Polygon {idx}")
                geom_dict = feature["geometry"]

                geom_wgs84 = force_2d(shape(geom_dict))
                if geom_wgs84.geom_type not in ("Polygon", "MultiPolygon"):
                    raise ValueError(
                        f"Feature '{poly_name}' has geometry type '{geom_wgs84.geom_type}'; "
                        "only Polygon and MultiPolygon are supported."
                    )

                geom_wgs84 = extract_polygonal(geom_wgs84)
                area_sqm = compute_geodesic_area_sqm(geom_wgs84)
                base_main = build_base_props(raw_props, poly_name, reserved_main)
                base_split = build_base_props(raw_props, poly_name, reserved_split)
                base_mosaic = build_base_props(raw_props, poly_name, reserved_mosaic)

                base_slug = sanitize_filename(poly_name)
                used_slugs[base_slug] = used_slugs.get(base_slug, 0) + 1
                poly_slug = (
                    base_slug if used_slugs[base_slug] == 1 else f"{base_slug}_{used_slugs[base_slug]}"
                )

                if progress_callback:
                    progress_callback(
                        f"[{idx}/{stats['polygons_total']}] Searching granules for '{poly_name}' "
                        f"({area_sqm:,.1f} m²)..."
                    )

                hits = search_granules_for_polygon(geom_wgs84, date_ranges, sources)

                # Case 1: No granules found in any requested date range
                if not hits:
                    stats["polygons_no_data"] += 1
                    stats["records_emitted"] += 1
                    main_rows.append(
                        {
                            **base_main,
                            "product": "",
                            "datetime_utc": "",
                            "time_diff_hours": "",
                            "parts_joined": 0,
                            "polygon_area_sqm": area_sqm,
                            "clear_wsa_sqm": "",
                            "clear_wsa_pct": "",
                            "all_wsa_sqm": "",
                            "all_wsa_pct": "",
                            "invalid_coverage_sqm": "",
                            "invalid_coverage_pct": "",
                            "valid_coverage_pct": "",
                            "tiles_used": "",
                            "granules_used": "",
                            "joined_parts_detail": "",
                            "raster_files": "",
                            "skipped": "true",
                            "skip_reason": "no_granules",
                        }
                    )
                    if hls_enabled:
                        hls_mosaic_rows.extend(
                            build_skipped_hls_mosaic_rows(
                                base_mosaic, date_ranges, area_sqm, parts_total=0, skip_reason="no_granules"
                            )
                        )
                    continue

                tile_meta = inspect_tile_metadata(hits)

                # Guard against transient auth/network failures where CMR returned hits
                # but none of the remote COG headers could be opened.
                if not tile_meta:
                    stats["granule_read_errors"] += 1
                    stats["records_emitted"] += 1
                    tiles_seen_str = "; ".join(sorted({h.mgrs_tile for h in hits}))
                    if progress_callback:
                        progress_callback(
                            f"  [red]Skipping '{poly_name}': failed to read remote image headers "
                            f"for all returned granules[/red]"
                        )
                    main_rows.append(
                        {
                            **base_main,
                            "product": "",
                            "datetime_utc": "",
                            "time_diff_hours": "",
                            "parts_joined": 0,
                            "polygon_area_sqm": area_sqm,
                            "clear_wsa_sqm": "",
                            "clear_wsa_pct": "",
                            "all_wsa_sqm": "",
                            "all_wsa_pct": "",
                            "invalid_coverage_sqm": "",
                            "invalid_coverage_pct": "",
                            "valid_coverage_pct": "",
                            "tiles_used": tiles_seen_str,
                            "granules_used": "",
                            "joined_parts_detail": "",
                            "raster_files": "",
                            "skipped": "true",
                            "skip_reason": "read_error",
                        }
                    )
                    if hls_enabled:
                        hls_mosaic_rows.extend(
                            build_skipped_hls_mosaic_rows(
                                base_mosaic,
                                date_ranges,
                                area_sqm,
                                parts_total=0,
                                skip_reason="read_error",
                                tiles_used=tiles_seen_str,
                            )
                        )
                    continue

                covering_tiles = find_covering_tiles(geom_wgs84, tile_meta)

                # Case 2: Polygon fully covered by >= 1 MGRS tile (single tile OR overlap zone)
                if covering_tiles:
                    stats["polygons_single_or_overlap"] += 1
                    if progress_callback and len(covering_tiles) > 1:
                        progress_callback(
                            f"  [cyan]Inside overlap of {len(covering_tiles)} covering tiles "
                            f"({', '.join(covering_tiles)}); using all covering granules[/cyan]"
                        )

                    poly_raster_dir = (resolved_raster_root / poly_slug) if download_rasters else None
                    obs_list, poly_mosaics = run_single_geometry_pipeline(
                        geom_wgs84=geom_wgs84,
                        all_hits=hits,
                        covering_tiles=covering_tiles,
                        date_ranges=date_ranges,
                        dedup_tolerance_minutes=dedup_tolerance_minutes,
                        download_rasters=download_rasters,
                        raster_dir=poly_raster_dir,
                        mosaic_file_prefix=poly_slug,
                        build_hls_mosaics=hls_enabled,
                        output_base_dir=output_base_dir,
                        stats=stats,
                        label=poly_name,
                        progress_callback=progress_callback,
                    )

                    if not obs_list:
                        stats["polygons_no_data"] += 1
                        stats["records_emitted"] += 1
                        covering_str = "; ".join(covering_tiles)
                        main_rows.append(
                            {
                                **base_main,
                                "product": "",
                                "datetime_utc": "",
                                "time_diff_hours": "",
                                "parts_joined": 0,
                                "polygon_area_sqm": area_sqm,
                                "clear_wsa_sqm": "",
                                "clear_wsa_pct": "",
                                "all_wsa_sqm": "",
                                "all_wsa_pct": "",
                                "invalid_coverage_sqm": "",
                                "invalid_coverage_pct": "",
                                "valid_coverage_pct": "",
                                "tiles_used": covering_str,
                                "granules_used": "",
                                "joined_parts_detail": "",
                                "raster_files": "",
                                "skipped": "true",
                                "skip_reason": "no_granules",
                            }
                        )
                        if hls_enabled:
                            hls_mosaic_rows.extend(
                                build_skipped_hls_mosaic_rows(
                                    base_mosaic,
                                    date_ranges,
                                    area_sqm,
                                    parts_total=1,
                                    skip_reason="no_granules",
                                    tiles_used=covering_str,
                                )
                            )
                        continue

                    for obs in obs_list:
                        stats["records_emitted"] += 1
                        m = obs.metrics
                        main_rows.append(
                            {
                                **base_main,
                                "product": PRODUCT_LABELS[obs.hit.collection_key],
                                "datetime_utc": format_iso_utc(obs.hit.acquisition_dt),
                                "time_diff_hours": 0.0,
                                "parts_joined": 1,
                                "polygon_area_sqm": area_sqm,
                                "clear_wsa_sqm": m.clear_wsa_sqm if m else "",
                                "clear_wsa_pct": m.clear_wsa_pct if m else "",
                                "all_wsa_sqm": m.all_wsa_sqm if m else "",
                                "all_wsa_pct": m.all_wsa_pct if m else "",
                                "invalid_coverage_sqm": m.invalid_area_sqm if m else "",
                                "invalid_coverage_pct": m.invalid_pct if m else "",
                                "valid_coverage_pct": m.valid_pct if m else "",
                                "tiles_used": obs.hit.mgrs_tile,
                                "granules_used": obs.hit.granule_id,
                                "joined_parts_detail": "",
                                "raster_files": obs.raster_path,
                                "skipped": "true" if obs.skipped else "false",
                                "skip_reason": obs.skip_reason,
                            }
                        )

                    if hls_enabled:
                        for dr_idx, (start_str, end_str) in enumerate(date_ranges):
                            res = poly_mosaics.get(dr_idx)
                            if res is None:
                                hls_mosaic_rows.append(
                                    {
                                        **base_mosaic,
                                        "date_range_start": start_str,
                                        "date_range_end": end_str,
                                        "product": HLS_MOSAIC_PRODUCT_LABEL,
                                        "observations_used": 0,
                                        "parts_total": 1,
                                        "parts_with_data": 0,
                                        "polygon_area_sqm": area_sqm,
                                        "max_clear_wsa_sqm": "",
                                        "max_clear_wsa_pct": "",
                                        "max_all_wsa_sqm": "",
                                        "max_all_wsa_pct": "",
                                        "invalid_coverage_sqm": "",
                                        "invalid_coverage_pct": "",
                                        "valid_coverage_pct": "",
                                        "tiles_used": "; ".join(covering_tiles),
                                        "granules_used": "",
                                        "mosaic_raster_files": "",
                                        "skipped": "true",
                                        "skip_reason": "no_hls_granules",
                                    }
                                )
                                if progress_callback:
                                    progress_callback(
                                        f"  [yellow]=> HLS Mosaic '{poly_name}' | {start_str} -> {end_str} | "
                                        f"no HLS observations[/yellow]"
                                    )
                            else:
                                m = res.metrics
                                hls_mosaic_rows.append(
                                    {
                                        **base_mosaic,
                                        "date_range_start": start_str,
                                        "date_range_end": end_str,
                                        "product": HLS_MOSAIC_PRODUCT_LABEL,
                                        "observations_used": res.observations_used,
                                        "parts_total": 1,
                                        "parts_with_data": 1,
                                        "polygon_area_sqm": area_sqm,
                                        "max_clear_wsa_sqm": m.clear_wsa_sqm,
                                        "max_clear_wsa_pct": m.clear_wsa_pct,
                                        "max_all_wsa_sqm": m.all_wsa_sqm,
                                        "max_all_wsa_pct": m.all_wsa_pct,
                                        "invalid_coverage_sqm": m.invalid_area_sqm,
                                        "invalid_coverage_pct": m.invalid_pct,
                                        "valid_coverage_pct": m.valid_pct,
                                        "tiles_used": "; ".join(res.tiles_used),
                                        "granules_used": "; ".join(res.granules_used),
                                        "mosaic_raster_files": res.raster_path,
                                        "skipped": "false",
                                        "skip_reason": "",
                                    }
                                )
                                if progress_callback:
                                    progress_callback(
                                        f"  [blue]=> HLS Mosaic '{poly_name}' | {start_str} -> {end_str} | "
                                        f"obs={res.observations_used} | valid={m.valid_pct:.1f}% | "
                                        f"invalid={m.invalid_pct:.1f}% | "
                                        f"max_clear_wsa={m.clear_wsa_pct:.1f}% | "
                                        f"max_all_wsa={m.all_wsa_pct:.1f}%[/blue]"
                                    )
                    continue

                # Case 3: Polygon spans multiple MGRS grids -> MECE split, run pipeline per part,
                # write 1 CSV per split + 1 joined CSV, and append joined rows to master CSV.
                parts, uncovered_area = partition_polygon_mece(geom_wgs84, tile_meta)

                if not parts or uncovered_area > 0.0:
                    stats["polygons_incomplete_coverage"] += 1
                    stats["records_emitted"] += 1
                    meta_tiles_str = "; ".join(sorted(tile_meta.keys()))
                    if progress_callback:
                        progress_callback(
                            f"  [yellow]Skipping '{poly_name}': available tiles leave "
                            f"{uncovered_area:,.1f} m² uncovered in requested date window(s)[/yellow]"
                        )
                    main_rows.append(
                        {
                            **base_main,
                            "product": "",
                            "datetime_utc": "",
                            "time_diff_hours": "",
                            "parts_joined": 0,
                            "polygon_area_sqm": area_sqm,
                            "clear_wsa_sqm": "",
                            "clear_wsa_pct": "",
                            "all_wsa_sqm": "",
                            "all_wsa_pct": "",
                            "invalid_coverage_sqm": "",
                            "invalid_coverage_pct": "",
                            "valid_coverage_pct": "",
                            "tiles_used": meta_tiles_str,
                            "granules_used": "",
                            "joined_parts_detail": "",
                            "raster_files": "",
                            "skipped": "true",
                            "skip_reason": "incomplete_tile_coverage",
                        }
                    )
                    if hls_enabled:
                        hls_mosaic_rows.extend(
                            build_skipped_hls_mosaic_rows(
                                base_mosaic,
                                date_ranges,
                                area_sqm,
                                parts_total=0,
                                skip_reason="incomplete_tile_coverage",
                                tiles_used=meta_tiles_str,
                            )
                        )
                    continue

                stats["polygons_split"] += 1
                if progress_callback:
                    tile_summary = ", ".join(f"{p.part_id}={p.assigned_tile} ({p.area_sqm:,.1f} m²)" for p in parts)
                    progress_callback(
                        f"  [magenta]Splitting '{poly_name}' across {len(parts)} MGRS grids: "
                        f"{tile_summary}[/magenta]"
                    )

                part_observations: dict[str, list[ObservationRecord]] = {}
                part_mosaics: dict[str, dict[int, HlsMosaicResult]] = {}

                for part in parts:
                    part_covering = find_covering_tiles(part.geom_wgs84, tile_meta)
                    if part.assigned_tile not in part_covering:
                        part_covering.insert(0, part.assigned_tile)

                    part_raster_dir = (
                        (resolved_raster_root / poly_slug / part.part_id) if download_rasters else None
                    )
                    part_obs, this_part_mosaics = run_single_geometry_pipeline(
                        geom_wgs84=part.geom_wgs84,
                        all_hits=hits,
                        covering_tiles=part_covering,
                        date_ranges=date_ranges,
                        dedup_tolerance_minutes=dedup_tolerance_minutes,
                        download_rasters=download_rasters,
                        raster_dir=part_raster_dir,
                        mosaic_file_prefix=f"{poly_slug}_{part.part_id}",
                        build_hls_mosaics=hls_enabled,
                        output_base_dir=output_base_dir,
                        stats=stats,
                        label=f"{poly_name} [{part.part_id}]",
                        progress_callback=progress_callback,
                    )
                    part_observations[part.part_id] = part_obs
                    part_mosaics[part.part_id] = this_part_mosaics

                    # Write individual CSV for this split part
                    part_rows: list[dict[str, Any]] = []
                    if not part_obs:
                        part_rows.append(
                            {
                                **base_split,
                                "part_id": part.part_id,
                                "assigned_tile": part.assigned_tile,
                                "part_area_sqm": part.area_sqm,
                                "full_polygon_area_sqm": area_sqm,
                                "product": "",
                                "datetime_utc": "",
                                "processing_datetime_utc": "",
                                "sensor": "",
                                "tile_used": "",
                                "granule_used": "",
                                "clear_wsa_sqm": "",
                                "clear_wsa_pct": "",
                                "all_wsa_sqm": "",
                                "all_wsa_pct": "",
                                "invalid_coverage_sqm": "",
                                "invalid_coverage_pct": "",
                                "valid_coverage_pct": "",
                                "total_pixels": "",
                                "valid_pixels": "",
                                "clear_water_pixels": "",
                                "all_water_pixels": "",
                                "raster_file": "",
                                "skipped": "true",
                                "skip_reason": "no_granules",
                            }
                        )
                    else:
                        for obs in part_obs:
                            m = obs.metrics
                            part_rows.append(
                                {
                                    **base_split,
                                    "part_id": part.part_id,
                                    "assigned_tile": part.assigned_tile,
                                    "part_area_sqm": part.area_sqm,
                                    "full_polygon_area_sqm": area_sqm,
                                    "product": PRODUCT_LABELS[obs.hit.collection_key],
                                    "datetime_utc": format_iso_utc(obs.hit.acquisition_dt),
                                    "processing_datetime_utc": format_iso_utc(obs.hit.processing_dt),
                                    "sensor": obs.hit.sensor,
                                    "tile_used": obs.hit.mgrs_tile,
                                    "granule_used": obs.hit.granule_id,
                                    "clear_wsa_sqm": m.clear_wsa_sqm if m else "",
                                    "clear_wsa_pct": m.clear_wsa_pct if m else "",
                                    "all_wsa_sqm": m.all_wsa_sqm if m else "",
                                    "all_wsa_pct": m.all_wsa_pct if m else "",
                                    "invalid_coverage_sqm": m.invalid_area_sqm if m else "",
                                    "invalid_coverage_pct": m.invalid_pct if m else "",
                                    "valid_coverage_pct": m.valid_pct if m else "",
                                    "total_pixels": m.total_pixels if m else "",
                                    "valid_pixels": m.valid_pixels if m else "",
                                    "clear_water_pixels": m.clear_water_pixels if m else "",
                                    "all_water_pixels": m.all_water_pixels if m else "",
                                    "raster_file": obs.raster_path,
                                    "skipped": "true" if obs.skipped else "false",
                                    "skip_reason": obs.skip_reason,
                                }
                            )

                    part_csv_path = splits_root_dir / f"{poly_slug}_{part.part_id}.csv"
                    write_csv_rows(part_csv_path, part_rows, user_prop_keys_split, SPLIT_PART_OUTPUT_COLUMNS)
                    split_files_written.append(str(part_csv_path))

                # Post-process: valid-coverage-first temporal join across split parts
                composites = join_split_part_observations(parts, part_observations, join_tolerance_days)
                joined_rows_for_poly: list[dict[str, Any]] = []

                if not composites:
                    stats["polygons_no_valid_join"] += 1
                    stats["records_emitted"] += 1
                    no_join_row = {
                        **base_main,
                        "product": "",
                        "datetime_utc": "",
                        "time_diff_hours": "",
                        "parts_joined": 0,
                        "polygon_area_sqm": area_sqm,
                        "clear_wsa_sqm": "",
                        "clear_wsa_pct": "",
                        "all_wsa_sqm": "",
                        "all_wsa_pct": "",
                        "invalid_coverage_sqm": "",
                        "invalid_coverage_pct": "",
                        "valid_coverage_pct": "",
                        "tiles_used": "; ".join(p.assigned_tile for p in parts),
                        "granules_used": "",
                        "joined_parts_detail": "",
                        "raster_files": "",
                        "skipped": "true",
                        "skip_reason": "no_valid_join",
                    }
                    joined_rows_for_poly.append(no_join_row)
                    main_rows.append(no_join_row)
                    if progress_callback:
                        progress_callback(
                            f"  [yellow]No valid joins within {join_tolerance_days} days for '{poly_name}'[/yellow]"
                        )
                else:
                    for comp in composites:
                        stats["records_emitted"] += 1
                        tiles_str = "; ".join(obs.hit.mgrs_tile for _, obs in comp.part_records)
                        granules_str = "; ".join(obs.hit.granule_id for _, obs in comp.part_records)
                        detail_str = format_joined_parts_detail(comp.part_records)
                        rasters_str = "; ".join(
                            obs.raster_path for _, obs in comp.part_records if obs.raster_path
                        )
                        joined_row = {
                            **base_main,
                            "product": PRODUCT_LABELS[comp.collection_key],
                            "datetime_utc": format_iso_utc(comp.earliest_dt),
                            "time_diff_hours": comp.time_diff_hours,
                            "parts_joined": len(comp.part_records),
                            "polygon_area_sqm": area_sqm,
                            "clear_wsa_sqm": comp.clear_wsa_sqm,
                            "clear_wsa_pct": comp.clear_wsa_pct,
                            "all_wsa_sqm": comp.all_wsa_sqm,
                            "all_wsa_pct": comp.all_wsa_pct,
                            "invalid_coverage_sqm": comp.invalid_area_sqm,
                            "invalid_coverage_pct": comp.invalid_pct,
                            "valid_coverage_pct": comp.valid_pct,
                            "tiles_used": tiles_str,
                            "granules_used": granules_str,
                            "joined_parts_detail": detail_str,
                            "raster_files": rasters_str,
                            "skipped": "false",
                            "skip_reason": "",
                        }
                        joined_rows_for_poly.append(joined_row)
                        main_rows.append(joined_row)

                        if progress_callback:
                            progress_callback(
                                f"  [green]=> Joined '{poly_name}' | {PRODUCT_LABELS[comp.collection_key]} | "
                                f"{format_iso_utc(comp.earliest_dt)} | diff={comp.time_diff_hours:.2f}h | "
                                f"valid={comp.valid_pct:.1f}% | "
                                f"clear_wsa={comp.clear_wsa_pct:.1f}% | "
                                f"all_wsa={comp.all_wsa_pct:.1f}%[/green]"
                            )

                joined_csv_path = splits_root_dir / f"{poly_slug}_joined.csv"
                write_csv_rows(joined_csv_path, joined_rows_for_poly, user_prop_keys_main, MAIN_OUTPUT_COLUMNS)
                split_files_written.append(str(joined_csv_path))

                if hls_enabled:
                    hls_mosaic_rows.extend(
                        aggregate_split_part_hls_mosaics(
                            base_mosaic=base_mosaic,
                            poly_name=poly_name,
                            area_sqm=area_sqm,
                            date_ranges=date_ranges,
                            parts=parts,
                            part_mosaics=part_mosaics,
                            progress_callback=progress_callback,
                        )
                    )

    write_csv_rows(output_path, main_rows, user_prop_keys_main, MAIN_OUTPUT_COLUMNS)
    if hls_enabled:
        stats["hls_mosaic_rows_emitted"] = len(hls_mosaic_rows)
        write_csv_rows(
            hls_mosaic_output_path,
            hls_mosaic_rows,
            user_prop_keys_mosaic,
            HLS_MOSAIC_OUTPUT_COLUMNS,
        )

    return stats

from __future__ import annotations

import numpy as np
from shapely.geometry import MultiPolygon, Polygon

from opera_dswx_geojson.processor import (
    compute_geodesic_area_sqm,
    compute_pixel_metrics,
    extract_datetime_iso,
    extract_mgrs_tile,
)


def test_extract_mgrs_tile() -> None:
    hls_id = "OPERA_L3_DSWx-HLS_T18TWL_20260512T154911Z_20260513T011200Z_S2A_30_v1.0"
    s1_id = "OPERA_L3_DSWx-S1_T44QKE_20260514T002210Z_20260514T120000Z_S1A_30_v1.0"
    assert extract_mgrs_tile(hls_id) == "T18TWL"
    assert extract_mgrs_tile(s1_id) == "T44QKE"


def test_extract_datetime_iso_fallback() -> None:
    granule_id = "OPERA_L3_DSWx-S1_T44QKE_20260514T002210Z_20260514T120000Z_S1A_30_v1.0"
    assert extract_datetime_iso({}, granule_id) == "2026-05-14T00:22:10Z"


def test_compute_pixel_metrics_hls() -> None:
    # 10 pixels at 900 sqm each: 2 not-water (0), 3 open-water (1), 1 partial-water (2),
    # 2 cloud (253), 1 snow (252), 1 fill (255)
    arr = np.array([0, 0, 1, 1, 1, 2, 253, 253, 252, 255], dtype=np.uint8)
    water_sqm, invalid_sqm, invalid_pct = compute_pixel_metrics(arr, 900.0, "hls")
    assert water_sqm == 3600.0
    assert invalid_sqm == 3600.0
    assert invalid_pct == 40.0


def test_compute_pixel_metrics_s1() -> None:
    # 10 pixels at 900 sqm each: 3 not-water (0), 2 open-water (1), 2 inundated veg (3),
    # 1 HAND masked (250), 1 layover/shadow (251), 1 fill (255)
    arr = np.array([0, 0, 0, 1, 1, 3, 3, 250, 251, 255], dtype=np.uint8)
    water_sqm, invalid_sqm, invalid_pct = compute_pixel_metrics(arr, 900.0, "s1")
    assert water_sqm == 3600.0
    assert invalid_sqm == 2700.0
    assert invalid_pct == 30.0


def test_compute_geodesic_area_handles_3d_and_multipolygon() -> None:
    poly_2d = Polygon([(80.0, 16.0), (80.01, 16.0), (80.01, 16.01), (80.0, 16.01), (80.0, 16.0)])
    poly_3d = Polygon([(80.0, 16.0, 0.0), (80.01, 16.0, 0.0), (80.01, 16.01, 0.0), (80.0, 16.01, 0.0), (80.0, 16.0, 0.0)])
    assert compute_geodesic_area_sqm(poly_2d) == compute_geodesic_area_sqm(poly_3d)

    # Opposite winding order inside a MultiPolygon should still sum positively
    poly_cw = Polygon([(80.02, 16.0), (80.02, 16.01), (80.03, 16.01), (80.03, 16.0), (80.02, 16.0)])
    mp = MultiPolygon([poly_2d, poly_cw])
    assert abs(compute_geodesic_area_sqm(mp) - (2 * compute_geodesic_area_sqm(poly_2d))) < 10.0
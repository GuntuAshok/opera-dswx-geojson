from __future__ import annotations

from datetime import datetime
from pathlib import Path

import click
from rich.console import Console
from rich.table import Table

from opera_dswx_geojson.processor import (
    DEFAULT_DEDUP_TOLERANCE_MINUTES,
    DEFAULT_JOIN_TOLERANCE_DAYS,
    process_geojson,
)

console = Console()

HELP_TEXT = """Measure surface water spread area (WSA) inside water body polygons using NASA OPERA
satellite maps (DSWx-HLS and DSWx-S1) and save time-series and temporal-mosaic results
to CSV spreadsheets.

\b
FIRST-TIME SETUP (NASA EARTHDATA ACCOUNT)
-----------------------------------------
A free NASA Earthdata account is required to access NASA satellite maps:
  1. Sign up at: https://urs.earthdata.nasa.gov/users/new (confirm your email).
  2. Run this tool once. When asked, enter your NASA Earthdata username and password.
  3. Your login is saved automatically -- you will not be asked again on future runs.

\b
HOW IT WORKS (UNDER THE HOOD)
-----------------------------
  1. Reads Only Your Area (No Full Satellite Downloads)
     Searches NASA's archive for optical water maps (DSWx-HLS: Sentinel-2 & Landsat 8/9)
     and radar water maps (DSWx-S1: Sentinel-1) in your date range(s), and fetches only
     the pixels covering each polygon.

  2. Two Water Spread Area Metrics (30 m resolution)
     Both clear/open water and total water are reported in square meters (*_sqm in CSV)
     and as a percentage of total polygon pixels (*_pct in CSV and on screen):
     - DSWx-HLS (optical):
         * clear_wsa: Open Water (1)
         * all_wsa:   Open Water (1) + Partial Surface Water (2)
         * invalid:   Snow/Ice (252), Cloud/Shadow (253), Ocean (254), Fill/NoData (255)
     - DSWx-S1 (radar):
         * clear_wsa: Open Water (1)
         * all_wsa:   Open Water (1) + Inundated Vegetation (3)
         * invalid:   HAND mask (250), Radar Layover/Shadow (251), Ocean (254), Fill (255)

  3. Per-Date-Range HLS Temporal Mosaic (Max-Water Composite)
     Whenever HLS is enabled, all deduplicated HLS observations inside each requested
     date range are composited pixel-by-pixel using strict max-water priority:
       Open Water (1) > Partial Water (2) > Not Water (0) > Invalid (252-254) > Fill (255)
     This produces maximum clear water (max_clear_wsa), maximum all water (max_all_wsa),
     and post-mosaic cloud/invalid coverage for every polygon and date range.

  4. Smart Handling of Duplicates, Overlaps & Large Water Bodies
     - Latest version only: If NASA reprocessed the same satellite pass within
       --dedup-tolerance-minutes (default 5 min), only the newest version is kept.
     - Overlap zones: If a polygon sits completely inside the overlap of two adjacent
       satellite map grids, passes from all covering grids are used to capture more dates,
       while removing duplicate readings of the same pass (within 5 min). For HLS mosaics,
       secondary tile passes are automatically aligned onto the primary grid.
     - Polygons crossing grid borders: Automatically split into non-overlapping parts so
       no water area is double-counted. Each part runs through the same pipeline, then
       matching parts from the same satellite product within --join-tolerance-days
       (default 3 days) are joined together -- prioritizing the highest valid (cloud-free)
       coverage first, and the smallest time gap second. Per-part HLS mosaics are also
       aggregated across all parts for each date range.

\b
OUTPUT FILES
------------
  - Main Time-Series CSV (<input>_dswx.csv or -o <path>):
      One row per polygon and date across all requested date ranges, with clear_wsa_sqm,
      clear_wsa_pct, all_wsa_sqm, all_wsa_pct, and valid/invalid coverage. For split
      polygons, includes the joined total, time gap ('time_diff_hours'), and exact details
      of which parts and satellite images were combined ('joined_parts_detail').
  - HLS Temporal Mosaic CSV (<output>_hls_mosaic.csv):
      Created automatically whenever 'hls' is included. One row per polygon per date range,
      with max_clear_wsa_sqm, max_clear_wsa_pct, max_all_wsa_sqm, max_all_wsa_pct, and
      post-mosaic valid/invalid coverage.
  - Split Polygon CSVs (<output>_splits/):
      Created automatically only when a polygon crosses grid borders:
        * <polygon>_part1.csv, <polygon>_part2.csv, ...  (1 CSV per split part)
        * <polygon>_joined.csv                           (joined results for that polygon)
  - Clipped Map Images (interactive prompt, or --download-rasters / --no-download-rasters):
      When enabled, saves small GeoTIFF water maps cropped strictly to each polygon's
      boundary (ready to open in QGIS) inside <output>_rasters/, including per-date-range
      HLS temporal mosaic GeoTIFFs under <output>_rasters/<polygon>/mosaics/.

\b
EXAMPLES
--------
  # Guided mode (asks for GeoJSON path, date range(s), and whether to download rasters)
  dswx

  # Single date window (asks whether to download rasters unless flag is provided)
  dswx -i lakes.geojson --date-range 2026-05-01 2026-05-31

  # Multiple date windows in one command without raster downloads (non-interactive)
  dswx -i lakes.geojson --date-range 2025-05-01 2025-05-31 \
       --date-range 2026-05-01 2026-05-31 --no-download-rasters

  # Custom output path, optical (HLS) only, 2-day join window, and save pass + mosaic maps
  dswx -i lakes.geojson -o out/lakes.csv --date-range 2026-05-01 2026-06-30 \
       --source hls --join-tolerance-days 2 --download-rasters
"""


def parse_date_str(value: str) -> datetime:
    try:
        return datetime.strptime(value.strip(), "%Y-%m-%d")
    except ValueError as exc:
        raise click.BadParameter(
            f"Invalid date '{value}'. Date must be in YYYY-MM-DD format (e.g., 2026-05-01)."
        ) from exc


def validate_date_ranges(
    ctx: click.Context,
    param: click.Parameter,
    value: tuple[tuple[str, str], ...],
) -> tuple[tuple[str, str], ...]:
    validated: list[tuple[str, str]] = []
    for start_str, end_str in value:
        start_dt = parse_date_str(start_str)
        end_dt = parse_date_str(end_str)
        if start_dt > end_dt:
            raise click.BadParameter(
                f"Start date '{start_str}' cannot be after end date '{end_str}'."
            )
        validated.append((start_str.strip(), end_str.strip()))
    return tuple(validated)


def prompt_date_ranges() -> list[tuple[str, str]]:
    """Interactive guided prompt for one or more (start, end) date windows."""
    ranges: list[tuple[str, str]] = []
    while True:
        idx = len(ranges) + 1
        prefix = f"Date range #{idx} - " if ranges else ""
        while True:
            start_str = click.prompt(f"{prefix}From date (YYYY-MM-DD)", type=str).strip()
            try:
                start_dt = parse_date_str(start_str)
                break
            except click.BadParameter as exc:
                console.print(f"[red]{exc.format_message()}[/red]")

        while True:
            end_str = click.prompt(f"{prefix}To date (YYYY-MM-DD)", type=str).strip()
            try:
                end_dt = parse_date_str(end_str)
            except click.BadParameter as exc:
                console.print(f"[red]{exc.format_message()}[/red]")
                continue
            if start_dt > end_dt:
                console.print(
                    f"[red]End date '{end_str}' cannot be before start date '{start_str}'.[/red]"
                )
                continue
            break

        ranges.append((start_str, end_str))
        if not click.confirm("Add another date range?", default=False):
            break
    return ranges


def validate_non_negative(ctx: click.Context, param: click.Parameter, value: float) -> float:
    if value < 0:
        raise click.BadParameter("Value must be 0 or greater.")
    return value


@click.command(help=HELP_TEXT, context_settings={"max_content_width": 100})
@click.option(
    "-i",
    "--input",
    "input_path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    prompt="Input GeoJSON file path",
    help="Path to your GeoJSON file containing water body polygons (WGS84 / lat-lon).",
)
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help="Where to save the output CSV table (defaults to <input>_dswx.csv).",
)
@click.option(
    "--date-range",
    "date_ranges",
    type=(str, str),
    multiple=True,
    callback=validate_date_ranges,
    metavar="START END",
    help=(
        "Date window in YYYY-MM-DD YYYY-MM-DD format. Repeat this option to query multiple "
        "separate windows in one run (e.g., --date-range 2025-05-01 2025-05-31 "
        "--date-range 2026-05-01 2026-05-31)."
    ),
)
@click.option(
    "--source",
    "sources",
    type=click.Choice(["hls", "s1"], case_sensitive=False),
    multiple=True,
    default=("hls", "s1"),
    show_default=True,
    help="Satellite water maps to include: 'hls' (optical) and/or 's1' (radar).",
)
@click.option(
    "--dedup-tolerance-minutes",
    type=float,
    default=DEFAULT_DEDUP_TOLERANCE_MINUTES,
    show_default=True,
    callback=validate_non_negative,
    help="Minutes window for treating two images from the same satellite product as the same pass.",
)
@click.option(
    "--join-tolerance-days",
    type=float,
    default=DEFAULT_JOIN_TOLERANCE_DAYS,
    show_default=True,
    callback=validate_non_negative,
    help="Maximum time gap (in days) allowed when joining parts of a split multi-grid polygon.",
)
@click.option(
    "--download-rasters/--no-download-rasters",
    default=None,
    help=(
        "Save polygon-clipped GeoTIFF water maps (per-pass and per-date-range HLS mosaics). "
        "If omitted, asks interactively."
    ),
)
@click.option(
    "--raster-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Folder to save clipped maps when raster download is enabled (defaults to <output>_rasters/).",
)
def main(
    input_path: Path,
    output_path: Path | None,
    date_ranges: tuple[tuple[str, str], ...],
    sources: tuple[str, ...],
    dedup_tolerance_minutes: float,
    join_tolerance_days: float,
    download_rasters: bool | None,
    raster_dir: Path | None,
) -> None:
    resolved_date_ranges = list(date_ranges) if date_ranges else prompt_date_ranges()
    selected_sources = [s.lower() for s in dict.fromkeys(sources)]
    hls_enabled = "hls" in selected_sources

    if download_rasters is None:
        raster_prompt = (
            "Download polygon-clipped GeoTIFF water maps (including HLS mosaics)?"
            if hls_enabled
            else "Download polygon-clipped GeoTIFF water maps?"
        )
        download_rasters = click.confirm(raster_prompt, default=raster_dir is not None)

    if output_path is None:
        output_path = input_path.with_name(f"{input_path.stem}_dswx.csv")

    hls_mosaic_preview = output_path.with_name(f"{output_path.stem}_hls_mosaic.csv")
    windows_display = ", ".join(f"{start} -> {end}" for start, end in resolved_date_ranges)
    window_label = "Date Windows:" if len(resolved_date_ranges) > 1 else "Date Window: "

    console.print(f"[bold cyan]Input GeoJSON:[/bold cyan]  {input_path}")
    console.print(f"[bold cyan]Output CSV:[/bold cyan]     {output_path}")
    if hls_enabled:
        console.print(f"[bold cyan]HLS Mosaic CSV:[/bold cyan] {hls_mosaic_preview}")
    console.print(f"[bold cyan]{window_label}[/bold cyan]   {windows_display}")
    console.print(f"[bold cyan]Sources:[/bold cyan]        {', '.join(s.upper() for s in selected_sources)}")
    console.print(f"[bold cyan]Dedup Window:[/bold cyan]   {dedup_tolerance_minutes:g} min")
    console.print(f"[bold cyan]Join Window:[/bold cyan]    {join_tolerance_days:g} days (highest valid coverage first)")
    console.print(f"[bold cyan]Save Maps:[/bold cyan]      {'Yes' if download_rasters else 'No'}\n")

    try:
        stats = process_geojson(
            input_path=input_path,
            output_path=output_path,
            date_ranges=resolved_date_ranges,
            sources=selected_sources,
            dedup_tolerance_minutes=dedup_tolerance_minutes,
            join_tolerance_days=join_tolerance_days,
            download_rasters=download_rasters,
            raster_dir=raster_dir,
            progress_callback=lambda msg: console.print(msg),
        )
    except (ValueError, RuntimeError) as exc:
        raise click.ClickException(str(exc)) from exc

    table = Table(title="OPERA DSWx Processing Summary")
    table.add_column("Metric", style="bold")
    table.add_column("Count", justify="right")
    table.add_row("Input Polygons", str(stats["polygons_total"]))
    table.add_row("Single-Grid / Overlap Polygons", str(stats["polygons_single_or_overlap"]))
    table.add_row("Multi-Grid Split Polygons", str(stats["polygons_split"]))
    table.add_row("No Satellite Images Found", str(stats["polygons_no_data"]))
    table.add_row("Incomplete Grid Coverage", str(stats["polygons_incomplete_coverage"]))
    table.add_row("Split Polygons With No Valid Join", str(stats["polygons_no_valid_join"]))
    table.add_row("Image Read Errors", str(stats["granule_read_errors"]))
    table.add_row("Main CSV Rows Written", str(stats["records_emitted"]))
    if hls_enabled:
        table.add_row("HLS Mosaic CSV Rows Written", str(stats["hls_mosaic_rows_emitted"]))
    if download_rasters:
        table.add_row("Clipped Pass Maps Saved", str(stats["rasters_saved"]))
        if hls_enabled:
            table.add_row("HLS Mosaic Maps Saved", str(stats["mosaic_rasters_saved"]))

    console.print()
    console.print(table)
    console.print(f"\n[bold green]Saved main CSV to:[/bold green] {output_path}")
    if stats["hls_mosaic_csv"]:
        console.print(f"[bold green]Saved HLS mosaic CSV to:[/bold green] {stats['hls_mosaic_csv']}")

    if stats["split_files_written"]:
        console.print("\n[bold cyan]Split & Joined CSVs saved:[/bold cyan]")
        for path_str in stats["split_files_written"]:
            console.print(f"  - {path_str}")

    if download_rasters and (stats["rasters_saved"] > 0 or stats["mosaic_rasters_saved"] > 0):
        console.print(f"\n[bold green]Saved clipped maps under:[/bold green] {stats['raster_root_dir']}")


if __name__ == "__main__":
    main()

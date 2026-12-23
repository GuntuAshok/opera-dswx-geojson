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

HELP_TEXT = """Measure surface water area inside water body polygons using NASA OPERA satellite maps
(DSWx-HLS and DSWx-S1) and save the time-series results to a CSV spreadsheet.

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

  2. How Pixels Are Counted (30 m resolution)
     - DSWx-HLS (optical): Water = Open Water (1), Partial Surface Water (2).
                           Invalid = Clouds, cloud shadows, snow/ice, ocean, or empty edges.
     - DSWx-S1  (radar):   Water = Open Water (1), Inundated Vegetation (3).
                           Invalid = HAND mask, terrain/radar shadows, ocean, or empty edges.

  3. Smart Handling of Duplicates, Overlaps & Large Water Bodies
     - Latest version only: If NASA reprocessed the same satellite pass within
       --dedup-tolerance-minutes (default 5 min), only the newest version is kept.
     - Overlap zones: If a polygon sits completely inside the overlap of two adjacent
       satellite map grids, passes from all covering grids are used to capture more dates,
       while removing duplicate readings of the same pass (within 5 min).
     - Polygons crossing grid borders: Automatically split into non-overlapping parts so
       no water area is double-counted. Each part runs through the same pipeline, then
       matching parts from the same satellite product within --join-tolerance-days
       (default 3 days) are joined together -- prioritizing the highest valid (cloud-free)
       coverage first, and the smallest time gap second.

\b
OUTPUT FILES
------------
  - Main CSV (<input>_dswx.csv or -o <path>):
      Spreadsheet-ready table with one row per polygon and date across all requested
      date ranges. For split polygons, includes the joined total, time gap
      ('time_diff_hours'), and exact details of which parts and satellite images were
      combined ('joined_parts_detail').
  - Split Polygon CSVs (<output>_splits/):
      Created automatically only when a polygon crosses grid borders:
        * <polygon>_part1.csv, <polygon>_part2.csv, ...  (1 CSV per split part)
        * <polygon>_joined.csv                           (joined results for that polygon)
  - Clipped Map Images (optional, --download-rasters):
      Off by default. When turned on, saves small GeoTIFF water maps cropped strictly
      to each polygon's boundary (ready to open in QGIS) inside <output>_rasters/.

\b
EXAMPLES
--------
  # Guided mode (asks you for the GeoJSON file and date range(s) step-by-step)
  dswx

  # Single date window (creates lakes_dswx.csv using both HLS and S1 maps)
  dswx -i lakes.geojson --date-range 2026-05-01 2026-05-31

  # Multiple date windows in one command (e.g., year-on-year comparison)
  dswx -i lakes.geojson --date-range 2025-05-01 2025-05-31 --date-range 2026-05-01 2026-05-31

  # Custom output path, optical (HLS) only, 2-day join window, and save clipped maps
  dswx -i lakes.geojson -o out/lakes.csv --date-range 2026-05-01 2026-06-30 \\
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
    default=False,
    show_default=True,
    help="Also save polygon-clipped GeoTIFF water maps (off by default).",
)
@click.option(
    "--raster-dir",
    type=click.Path(file_okay=False, path_type=Path),
    default=None,
    help="Folder to save clipped maps when --download-rasters is on (defaults to <output>_rasters/).",
)
def main(
    input_path: Path,
    output_path: Path | None,
    date_ranges: tuple[tuple[str, str], ...],
    sources: tuple[str, ...],
    dedup_tolerance_minutes: float,
    join_tolerance_days: float,
    download_rasters: bool,
    raster_dir: Path | None,
) -> None:
    resolved_date_ranges = list(date_ranges) if date_ranges else prompt_date_ranges()

    if output_path is None:
        output_path = input_path.with_name(f"{input_path.stem}_dswx.csv")

    selected_sources = [s.lower() for s in dict.fromkeys(sources)]
    windows_display = ", ".join(f"{start} -> {end}" for start, end in resolved_date_ranges)
    window_label = "Date Windows:" if len(resolved_date_ranges) > 1 else "Date Window: "

    console.print(f"[bold cyan]Input GeoJSON:[/bold cyan]  {input_path}")
    console.print(f"[bold cyan]Output CSV:[/bold cyan]     {output_path}")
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
    if download_rasters:
        table.add_row("Clipped Maps Saved", str(stats["rasters_saved"]))

    console.print()
    console.print(table)
    console.print(f"\n[bold green]Saved main CSV to:[/bold green] {output_path}")

    if stats["split_files_written"]:
        console.print("\n[bold cyan]Split & Joined CSVs saved:[/bold cyan]")
        for path_str in stats["split_files_written"]:
            console.print(f"  - {path_str}")

    if download_rasters and stats["rasters_saved"] > 0:
        console.print(f"\n[bold green]Saved clipped maps under:[/bold green] {stats['raster_root_dir']}")


if __name__ == "__main__":
    main()

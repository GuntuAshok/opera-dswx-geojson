from __future__ import annotations

from datetime import datetime
from pathlib import Path

import click
from rich.console import Console
from rich.table import Table

from opera_dswx_geojson.processor import process_geojson

console = Console()


def validate_date(ctx: click.Context, param: click.Parameter, value: str) -> str:
    try:
        datetime.strptime(value, "%Y-%m-%d")
    except ValueError as exc:
        raise click.BadParameter("Date must be in YYYY-MM-DD format (e.g., 2026-05-01).") from exc
    return value


@click.command()
@click.option(
    "-i",
    "--input",
    "input_path",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    prompt="Input GeoJSON file path",
    help="Path to input GeoJSON FeatureCollection containing Polygon features.",
)
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(dir_okay=False, path_type=Path),
    default=None,
    help="Path for output GeoJSON file (defaults to <input>_dswx.geojson).",
)
@click.option(
    "--from-date",
    prompt="From date (YYYY-MM-DD)",
    callback=validate_date,
    help="Start date in YYYY-MM-DD format.",
)
@click.option(
    "--to-date",
    prompt="To date (YYYY-MM-DD)",
    callback=validate_date,
    help="End date in YYYY-MM-DD format.",
)
@click.option(
    "--source",
    "sources",
    type=click.Choice(["hls", "s1"], case_sensitive=False),
    multiple=True,
    default=("hls", "s1"),
    show_default=True,
    help="OPERA DSWx products to query: 'hls' (OPERA_L3_DSWX-HLS_V1) and/or 's1' (OPERA_L3_DSWX-S1_V1).",
)
def main(
    input_path: Path,
    output_path: Path | None,
    from_date: str,
    to_date: str,
    sources: tuple[str, ...],
) -> None:
    """Compute NASA OPERA DSWx-HLS & DSWx-S1 water spread and cloud/invalid coverage per polygon."""
    if datetime.strptime(from_date, "%Y-%m-%d") > datetime.strptime(to_date, "%Y-%m-%d"):
        raise click.BadParameter("'from-date' cannot be after 'to-date'.")

    if output_path is None:
        output_path = input_path.with_name(f"{input_path.stem}_dswx.geojson")

    selected_sources = [s.lower() for s in dict.fromkeys(sources)]

    console.print(f"[bold cyan]Input:[/bold cyan]   {input_path}")
    console.print(f"[bold cyan]Output:[/bold cyan]  {output_path}")
    console.print(f"[bold cyan]Window:[/bold cyan]  {from_date} -> {to_date}")
    console.print(f"[bold cyan]Sources:[/bold cyan] {', '.join(s.upper() for s in selected_sources)}\n")

    try:
        stats = process_geojson(
            input_path=input_path,
            output_path=output_path,
            from_date=from_date,
            to_date=to_date,
            sources=selected_sources,
            progress_callback=lambda msg: console.print(msg),
        )
    except (ValueError, RuntimeError) as exc:
        raise click.ClickException(str(exc)) from exc

    table = Table(title="OPERA DSWx Processing Summary")
    table.add_column("Metric", style="bold")
    table.add_column("Count", justify="right")
    table.add_row("Input Polygons", str(stats["polygons_total"]))
    table.add_row("Skipped (Multi-Grid Overlap)", str(stats["polygons_skipped_overlap"]))
    table.add_row("No Granules Found", str(stats["polygons_no_data"]))
    table.add_row("Granule Read Errors", str(stats["granule_read_errors"]))
    table.add_row("Output GeoJSON Features", str(stats["records_emitted"]))

    console.print()
    console.print(table)
    console.print(f"\n[bold green]Saved output GeoJSON to:[/bold green] {output_path}")


if __name__ == "__main__":
    main()
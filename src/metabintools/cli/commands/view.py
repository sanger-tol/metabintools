from itertools import chain
from typing import IO

import click
from loguru import logger

from metabintools.bins_format import BinsFormatError
from metabintools.dataclasses.binset import BinsStream, select_bins
from metabintools.export.binset_exporter import (
    header_and_bin_lines,
    open_output,
    write_lines,
)
from metabintools.query.query_parser import get_available_fields


@click.command("view")
@click.option(
    "--compress",
    "-z",
    "compress",
    is_flag=True,
    help="(optional) Compress the output using zstd.",
)
@click.option(
    "--output",
    "-o",
    type=click.Path(dir_okay=False, allow_dash=True),
    default="-",
    required=False,
    help="Output file for filtered bins (defaults to stdout)",
)
@click.option(
    "--list-fields",
    is_flag=True,
    help="List all available fields for filtering and exit.",
)
@click.argument(
    "binsfile",
    type=click.File("rb"),
    required=False,
    help="Input BINS file to filter",
)
@click.argument(
    "query",
    required=False,
    help="Filter query expression (e.g., 'group == \"high_quality\" and completeness >= 90')",
)
def view_bins(
    binsfile: IO | None,
    query: str | None,
    output: str,
    compress: bool = False,
    list_fields: bool = False,
):
    """Filter bins from a BINS file based on a query expression.

    Examples:
        # Filter by group
        metabintools filter input.bin 'group == "high_quality"' -o output.bin

        # Filter by completeness and contamination
        metabintools filter input.bin 'completeness >= 90 and contamination <= 5' -o output.bin

        # Filter by taxonomy
        metabintools filter input.bin 'phylum == "Bacteroidetes"' -o output.bin

        # Combine multiple conditions
        metabintools filter input.bin 'group == "archaea" and completeness >= 80' -o output.bin
    """
    try:
        if list_fields:
            click.echo("Available fields for filtering:")
            for field, description in sorted(get_available_fields().items()):
                click.echo(f"  {field:20} - {description}")
            return

        if binsfile is None:
            logger.error("BINSFILE argument is required (unless using --list-fields)")
            raise click.ClickException(
                "BINSFILE argument is required (unless using --list-fields)"
            )

        logger.info("Reading BINS file...")
        stream = BinsStream(binsfile)
        bins = stream.bins

        if query is None or query.strip() == "":
            logger.info("No filter query provided, writing full BINS file.")
        elif bins is None:
            logger.warning("No bins found in input file.")
        else:
            total = len(bins)
            logger.info(f"Filtering {total} bins with query: {query}")

            try:
                bins = select_bins(bins, query)
            except ValueError as e:
                raise click.ClickException(f"Invalid filter query: {e}")

            logger.info(f"Filter complete: {len(bins)} of {total} bins matched.")

        logger.info("Writing filtered BINS file...")
        contig_lines = (line for _, _, line in stream.contig_lines())
        with open_output(output) as out:
            write_lines(
                out,
                chain(header_and_bin_lines(stream.program_lines, bins), contig_lines),
                compress=compress,
            )
        logger.info("Filter operation completed successfully.")

    except click.ClickException:
        raise
    except BinsFormatError as e:
        logger.error(f"Invalid BINS file: {e}")
        raise click.ClickException(f"Invalid BINS file: {e}")
    except OSError as e:
        logger.error(f"File I/O error: {e}")
        raise click.ClickException(f"File I/O error: {e}")

from itertools import chain
from typing import IO

import click
from loguru import logger

from metabintools.bins_format import BinsFormatError
from metabintools.dataclasses.binset import BinsStream, sort_bins
from metabintools.export.binset_exporter import (
    header_and_bin_lines,
    open_output,
    write_lines,
)
from metabintools.operations.rename import rename_bins as apply_rename_bins
from metabintools.query.query_parser import get_available_fields


@click.command("rename")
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
    help="Output file for renamed bins (defaults to stdout)",
)
@click.option(
    "--bin-name",
    "-n",
    type=str,
    default=None,
    required=True,
    help="Name to assign to the bin group. Can include fields from the bin object itself, e.g. 'bin_{taxon}'. Always appends a _{n} count to avoid collisions. The list of fields can be viewed with --list-fields.",
)
@click.option(
    "--list-fields",
    is_flag=True,
    help="List all available fields for filtering and exit.",
)
@click.argument(
    "binsfile",
    type=click.File("rb"),
    nargs=1,
    required=True,
    help="Input BINS file to rename bins in.",
)
def rename_bins(
    binsfile: IO,
    output: str,
    bin_name: str,
    list_fields: bool = False,
    compress: bool = False,
):
    """Rename bins in a BINS file."""
    try:
        if list_fields:
            click.echo("Available fields for filtering:")
            for field, description in sorted(get_available_fields().items()):
                click.echo(f"  {field:20} - {description}")
            return

        logger.info(f"Reading BINSfile from {binsfile.name}...")
        stream = BinsStream(binsfile)
        bins = stream.bins

        if bins is None:
            logger.warning("No bins to rename!")
        else:
            logger.info(f"Renaming bins with template: {bin_name}")
            bins = sort_bins(apply_rename_bins(bins, bin_name))

        logger.info("Writing renamed BINS file...")
        contig_lines = (line for _, _, line in stream.contig_lines())
        with open_output(output) as out:
            write_lines(
                out,
                chain(header_and_bin_lines(stream.program_lines, bins), contig_lines),
                compress=compress,
            )
        logger.info("Rename operation completed successfully.")

    except BinsFormatError as e:
        logger.error(f"Invalid BINS file: {e}")
        raise click.ClickException(f"Invalid BINS file: {e}")
    except OSError as e:
        logger.error(f"File I/O error: {e}")
        raise click.ClickException(f"File I/O error: {e}")
    except ValueError as e:
        logger.error(f"Invalid rename template: {e}")
        raise click.ClickException(f"Invalid rename template: {e}")

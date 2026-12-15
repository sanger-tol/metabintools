from pathlib import Path
from typing import IO

import click
from loguru import logger

from metabintools.bins_format import BinsFormatError
from metabintools.dataclasses.binset import BinsStream
from metabintools.export.binset_exporter import write_bin_summary_tsv


@click.command("bins")
@click.option(
    "--output",
    "-o",
    type=click.Path(exists=False),
    required=True,
    help="Output TSV file path for bin summary",
)
@click.option(
    "--include-statistics/--no-include-statistics",
    "-s/-S",
    help="(optional) Include statistics in the output.",
    default=True,
)
@click.option(
    "--include-taxonomy/--no-include-taxonomy",
    "-t/-T",
    help="(optional) Include taxonomy in the output.",
    default=True,
)
@click.argument(
    "binsfile",
    type=click.File("rb"),
    nargs=1,
    required=True,
    help="The BINS file to summarise.",
)
def summarise_bins(
    binsfile: IO,
    output: str,
    include_statistics: bool = True,
    include_taxonomy: bool = True,
):
    """Write a summary of the bins in the BINS file to the output."""
    try:
        logger.info("Reading BINS file(s)...")
        bins = BinsStream(binsfile).bins

        output_path = Path(output)
        logger.info(f"Writing bin summary to {output_path}")

        write_bin_summary_tsv(
            bins,
            output_path=output_path,
            include_statistics=include_statistics,
            include_taxonomy=include_taxonomy,
        )

        logger.info("Bin summary completed successfully.")

    except click.ClickException:
        raise
    except BinsFormatError as e:
        logger.error(f"Invalid BINS file: {e}")
        raise click.ClickException(f"Invalid BINS file: {e}")
    except OSError as e:
        logger.error(f"File I/O error: {e}")
        raise click.ClickException(f"File I/O error: {e}")

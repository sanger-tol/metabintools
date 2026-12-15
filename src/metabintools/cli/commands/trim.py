from collections.abc import Iterator
from itertools import chain
from typing import IO

import click
from loguru import logger

from metabintools.bins_format import BinsFormatError
from metabintools.dataclasses.binset import BinsStream
from metabintools.export.binset_exporter import (
    header_and_bin_lines,
    open_output,
    write_lines,
)


@click.command("trim")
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
    help="Output file for trimmed bins (defaults to stdout)",
)
@click.argument(
    "binsfile",
    type=click.File("rb"),
    nargs=1,
    required=True,
    help="Input BINS file to trim.",
)
def trim(
    binsfile: IO,
    output: str,
    compress: bool = False,
):
    """Trim a BINS file by removing unreferenced contigs."""
    try:
        logger.info(f"Reading BINS file from {binsfile.name}...")
        stream = BinsStream(binsfile)
        bins = stream.bins
        referenced = {contig_id for bin in bins or [] for contig_id in bin.contigs}

        logger.info("Trimming unreferenced contigs...")
        logger.info("Writing trimmed BINS file...")
        with open_output(output) as out:
            write_lines(
                out,
                chain(
                    header_and_bin_lines(stream.program_lines, bins),
                    _referenced_contig_lines(stream, referenced),
                ),
                compress=compress,
            )
        logger.info("Trim operation completed successfully.")

    except BinsFormatError as e:
        logger.error(f"Invalid BINS file: {e}")
        raise click.ClickException(f"Invalid BINS file: {e}")
    except OSError as e:
        logger.error(f"File I/O error: {e}")
        raise click.ClickException(f"File I/O error: {e}")


def _referenced_contig_lines(stream: BinsStream, referenced: set[str]) -> Iterator[str]:
    """Yield the CONTIG and ANNOT lines of the contigs that bins reference.

    Contigs keep their input order. The output is written as it is read, so if a
    referenced contig is missing, the error is raised after the earlier lines have
    been written.
    """
    known: set[str] = set()
    kept: set[str] = set()
    for record, owner, line in stream.contig_lines():
        if record == "CONTIG":
            if owner in known:
                raise BinsFormatError(f"Duplicate contig {owner}.")
            known.add(owner)
            if owner in referenced:
                kept.add(owner)
                yield line
        elif owner in kept:
            yield line
        elif owner not in known:
            raise BinsFormatError(f"Annotation refers to unknown contig {owner}.")

    missing = referenced - kept
    if missing:
        raise BinsFormatError(
            "Bins reference contigs with no CONTIG line: " + ", ".join(sorted(missing))
        )

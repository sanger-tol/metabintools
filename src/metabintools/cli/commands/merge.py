from contextlib import ExitStack
from typing import IO

import click
from loguru import logger

from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.binset import BinSet
from metabintools.dataclasses.sequence_store import SequenceStore
from metabintools.export.binset_exporter import BinSetExporter, open_output
from metabintools.operations.merge import MergeInput, merge_binsets


@click.command("merge")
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
    help="Output file for merged BINS files (defaults to stdout)",
)
@click.argument(
    "binsfiles",
    type=click.File("rb"),
    nargs=-1,
    required=True,
    help="Input BINS files to merge",
)
def merge(
    binsfiles: list[IO],
    output: str,
    compress: bool = False,
):
    """Merge a set of BINS files together."""
    try:
        with ExitStack() as stack:
            logger.info(f"Reading {len(binsfiles)} BINS file(s)...")
            inputs = []
            for i, binsfile in enumerate(binsfiles, 1):
                logger.info(f"Reading BINS file {i}/{len(binsfiles)}: {binsfile.name}")
                sequences = stack.enter_context(SequenceStore())
                annotations = stack.enter_context(AnnotationStore())
                binset = BinSet.read_binsfile(
                    binsfile,
                    include_sequences=False,
                    sequence_store=sequences,
                    annotation_store=annotations,
                )
                inputs.append(MergeInput(binset, sequences, annotations))

            out_sequences = stack.enter_context(SequenceStore())
            out_annotations = stack.enter_context(AnnotationStore())

            logger.info(f"Merging {len(binsfiles)} BINS files...")
            merged = merge_binsets(
                inputs,
                out_sequences=out_sequences,
                out_annotations=out_annotations,
            )

            out = stack.enter_context(open_output(output))
            logger.info("Writing merged BINS file...")
            BinSetExporter(
                merged, sequences=out_sequences, annotations=out_annotations
            ).write_binsfile(out, compress=compress)
        logger.info("Merge operation completed successfully.")

    except click.ClickException:
        raise
    except OSError as e:
        logger.error(f"File I/O error: {e}")
        raise click.ClickException(f"File I/O error: {e}")

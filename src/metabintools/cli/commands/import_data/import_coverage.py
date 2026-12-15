from contextlib import ExitStack
from pathlib import Path
from typing import IO

import click
from loguru import logger

from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.binset import BinSet
from metabintools.dataclasses.sequence_store import SequenceStore
from metabintools.enums import CoverageTool
from metabintools.export.binset_exporter import BinSetExporter, open_output


@click.command("coverage")
@click.option(
    "--compress",
    "-z",
    "compress",
    is_flag=True,
    help="(optional) Compress the output using zstd.",
)
@click.option(
    "--coverage",
    type=click.Path(exists=True, dir_okay=False, file_okay=True),
    help="Coverage file with contig-level coverage information",
    required=True,
)
@click.option(
    "--tool",
    type=click.Choice(CoverageTool),
    help="Tool used to estimate coverage",
    required=False,
    default=CoverageTool.metabat,
)
@click.option(
    "--column-regex",
    type=str,
    help="A regular expression that uniquely identifies the sample coverage column in the coverage input file.",
    required=True,
)
@click.option(
    "--output",
    "-o",
    type=click.Path(dir_okay=False, allow_dash=True),
    default="-",
    required=False,
)
@click.argument(
    "binsfile",
    type=click.File("rb"),
    required=True,
    default="-",
    help="The BINS file to annotate",
)
def import_coverage(
    binsfile: IO,
    coverage: str,
    output: str,
    tool: CoverageTool,
    column_regex: str,
    compress: bool = False,
):
    """Add quality scores to a BINS file from a coverage file.

    The coverage file must come from Metabat2's jgi_summarize_bam_depths script.
    """
    try:
        with ExitStack() as stack:
            logger.info("Reading BINS file...")
            sequences = stack.enter_context(SequenceStore())
            annotations = stack.enter_context(AnnotationStore())
            binset = BinSet.read_binsfile(
                binsfile,
                include_sequences=False,
                sequence_store=sequences,
                annotation_store=annotations,
            )

            logger.info(f"Adding coverage data from {Path(coverage).name}...")
            out_binset = binset.add_contig_coverage(Path(coverage), tool, column_regex)

            logger.info("Updating statistics...")
            out_binset = out_binset.update_statistics(annotations=annotations)

            out = stack.enter_context(open_output(output))
            logger.info("Writing BINS file...")
            BinSetExporter(
                out_binset, sequences=sequences, annotations=annotations
            ).write_binsfile(out, compress=compress)
        logger.info("Coverage import completed successfully.")

    except click.ClickException:
        raise
    except OSError as e:
        logger.error(f"File I/O error: {e}")
        raise click.ClickException(f"File I/O error: {e}")

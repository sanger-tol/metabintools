from contextlib import ExitStack
from pathlib import Path
from typing import IO

import click
from loguru import logger

from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.binset import BinSet
from metabintools.dataclasses.sequence_store import SequenceStore
from metabintools.export.binset_exporter import BinSetExporter, open_output


@click.command("annotation")
@click.option(
    "--compress",
    "-z",
    "compress",
    is_flag=True,
    help="(optional) Compress the output using zstd.",
)
@click.option(
    "--gff",
    type=click.Path(exists=True, dir_okay=False, file_okay=True),
    help="A GFF file to add the annotations from. Can be supplied multiple times.",
    required=True,
    multiple=True,
)
@click.option(
    "--overwrite",
    is_flag=True,
    default=False,
    help="Overwrite existing annotations if they already exist",
    required=False,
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
    help="Input BINS file to add annotations to.",
)
def import_annotation(
    binsfile: IO,
    gff: tuple[str, ...],
    output: str,
    compress: bool = False,
    overwrite: bool = False,
):
    """Add annotations from one or more GFF files to a BINS file"""
    try:
        with ExitStack() as stack:
            logger.info("Reading BINS file...")
            sequences = stack.enter_context(SequenceStore())
            annotations = stack.enter_context(AnnotationStore())
            annotated_binset = BinSet.read_binsfile(
                binsfile,
                include_sequences=False,
                sequence_store=sequences,
                annotation_store=annotations,
            )

            for i, gff_path in enumerate(gff):
                logger.info(f"Adding annotations from {Path(gff_path).name}...")
                # Each GFF writes to a new store, which replaces the previous one once
                # complete, so a failed GFF leaves the earlier annotations intact.
                target = stack.enter_context(AnnotationStore())
                try:
                    # Only the first file may overwrite; later files append so that
                    # annotations from earlier GFFs are not discarded.
                    annotated_binset = annotated_binset.add_contig_annotations(
                        Path(gff_path),
                        overwrite=overwrite and i == 0,
                        annotations=annotations,
                        target=target,
                    )
                except (ValueError, KeyError) as e:
                    logger.error(f"Failed to add annotations: {e}")
                    raise click.ClickException(f"Failed to add annotations: {e}")
                annotations.close()
                annotations = target

            logger.info("Updating statistics...")
            annotated_binset = annotated_binset.update_statistics(
                annotations=annotations
            )

            out = stack.enter_context(open_output(output))
            logger.info("Writing BINS file...")
            BinSetExporter(
                annotated_binset, sequences=sequences, annotations=annotations
            ).write_binsfile(out, compress=compress)
        logger.info("Annotation import completed successfully.")

    except click.ClickException:
        raise
    except OSError as e:
        logger.error(f"File I/O error: {e}")
        raise click.ClickException(f"File I/O error: {e}")

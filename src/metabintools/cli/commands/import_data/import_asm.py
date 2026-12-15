from contextlib import ExitStack
from pathlib import Path

import click
from loguru import logger

from metabintools.dataclasses.binset import BinSet
from metabintools.dataclasses.sequence_store import SequenceStore
from metabintools.enums import Assembler
from metabintools.export.binset_exporter import BinSetExporter, open_output
from metabintools.import_data.assembly import parse_assembly_fasta


@click.command("asm")
@click.option(
    "--compress",
    "-z",
    "compress",
    is_flag=True,
    help="(optional) Compress the output using zstd.",
)
@click.option(
    "--assembler",
    type=click.Choice(Assembler),
    help="Name of the assembler used to produce the assembly (optional)",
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
    "assembly",
    type=click.Path(exists=True, dir_okay=False, file_okay=True),
    help="The assembly to import.",
)
def import_assembly(
    assembly: str, assembler: Assembler | None, output: str, compress: bool = False
):
    """Import a metagenome assembly to initialise a BINS file."""
    try:
        with ExitStack() as stack:
            assembly_path = Path(assembly)
            logger.info(f"Parsing assembly: {assembly_path.name}")

            sequences = stack.enter_context(SequenceStore())
            try:
                parsed_assembly = parse_assembly_fasta(
                    assembly_path,
                    assembler,
                    sequences=sequences,
                )
            except RuntimeError as e:
                logger.error(f"Failed to parse assembly: {e}")
                raise click.ClickException(f"Failed to parse assembly: {e}")

            logger.info(
                "Successfully parsed assembly with "
                f"{len(parsed_assembly) if parsed_assembly else 0} contig(s)"
            )

            binset = BinSet(contigs=parsed_assembly, bins=None)

            out = stack.enter_context(open_output(output))
            logger.info("Writing BINS file...")
            BinSetExporter(binset, sequences=sequences).write_binsfile(
                out, compress=compress
            )
        logger.info("Assembly import completed successfully.")

    except click.ClickException:
        raise
    except OSError as e:
        logger.error(f"File I/O error: {e}")
        raise click.ClickException(f"File I/O error: {e}")

from dataclasses import dataclass

import click
from loguru import logger

from metabintools.bins_format import merge_program_lines
from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.binset import BinSet
from metabintools.dataclasses.contig import Contig
from metabintools.dataclasses.sequence_store import SequenceStore


@dataclass(frozen=True)
class MergeInput:
    """
    A BinSet to merge, with the stores its sequences and annotations were read into.

    A store must be given for each field that was read into it, since the contigs no
    longer hold that field.
    """

    binset: BinSet
    sequences: SequenceStore | None = None
    annotations: AnnotationStore | None = None


def _sequence_of(
    contig_id: str, contig: Contig, sequences: SequenceStore | None
) -> str | None:
    return contig.sequence if sequences is None else sequences.read(contig_id)


def merge_binsets(
    inputs: list[MergeInput],
    out_sequences: SequenceStore | None = None,
    out_annotations: AnnotationStore | None = None,
) -> BinSet:
    """
    Merge multiple BinSet objects into a single BinSet.

    A contig present in several inputs takes the last input's values, after checking
    that its sequence matches the others. If `out_sequences` or `out_annotations` is
    given, each merged contig's sequence or annotations are copied into it, and the
    returned contigs have them set to None.

    Args:
        inputs (list[MergeInput]): The BinSets to merge.
        out_sequences (SequenceStore | None): Store for the merged sequences. Required
            if any input has a sequence store.
        out_annotations (AnnotationStore | None): Store for the merged annotations.
            Required if any input has an annotation store.

    Returns:
        BinSet: The merged BinSet object.

    Raises:
        ValueError: If an input has a store that no output store is given for.
        click.ClickException: If a contig's sequence differs between inputs, or a bin
            appears in more than one input.
    """
    if out_sequences is None and any(i.sequences is not None for i in inputs):
        raise ValueError(
            "out_sequences is required when an input has a sequence store."
        )
    if out_annotations is None and any(i.annotations is not None for i in inputs):
        raise ValueError(
            "out_annotations is required when an input has an annotation store."
        )

    out_contigs = {}
    out_bins = {}

    for idx, merge_input in enumerate(inputs):
        logger.info(f"Processing bin set {idx}.")

        for contig_id, contig in merge_input.binset.contigs.items():
            if contig_id in out_contigs:
                if _sequence_of(
                    contig_id, out_contigs[contig_id], out_sequences
                ) != _sequence_of(contig_id, contig, merge_input.sequences):
                    logger.error(f"Contig {contig_id} differs between binsets")
                    raise click.ClickException(
                        f"Contig {contig_id} differs between binsets"
                    )
            elif out_sequences is not None:
                sequence = _sequence_of(contig_id, contig, merge_input.sequences)
                if sequence is None:
                    raise ValueError(f"Contig {contig_id} has no sequence.")
                out_sequences.add_sequence(contig_id, sequence)

            logger.debug(f"Adding contig {contig_id}")
            update: dict[str, None] = {}
            if out_sequences is not None and contig.sequence is not None:
                update["sequence"] = None
            if out_annotations is not None:
                if merge_input.annotations is None:
                    annotations = contig.annotations
                else:
                    annotations = merge_input.annotations.read_annotations(contig_id)
                out_annotations.add_annotations(contig_id, annotations)
                if contig.annotations is not None:
                    update["annotations"] = None
            if update:
                contig = contig.model_copy(update=update)
            out_contigs[contig_id] = contig

        if merge_input.binset.bins is not None:
            for bin in merge_input.binset.bins:
                if out_bins.get(bin.id) is not None:
                    logger.error(f"Bin {bin.id} is in two separate datasets!")
                    raise click.ClickException(
                        f"Bin {bin.id} is in two separate datasets!"
                    )

                logger.debug(f"Adding bin {bin.id}")
                out_bins[bin.id] = bin

    program_lines = merge_program_lines([i.binset.program_lines for i in inputs])
    return BinSet(
        contigs=out_contigs,
        bins=list(out_bins.values()),
        program_lines=program_lines,
    )._sort_all()

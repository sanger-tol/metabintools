import os
from array import array
from collections.abc import Callable, Iterable
from pathlib import Path
from typing import BinaryIO

from loguru import logger

from metabintools.dataclasses.annotation import Annotation, Frame, Strand
from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.contig import Contig


def parse_gff_line(raw: str) -> Annotation | None:
    """Parse one GFF3 line into an Annotation.

    Args:
        raw: A line of a GFF3 file, including any line terminator.

    Returns:
        The parsed Annotation, or None for blank lines, comments, and lines that
        cannot be parsed.
    """
    line = raw.strip()
    if not line or line.startswith("#"):
        return None

    fields = line.split("\t")
    if len(fields) < 8:
        logger.debug(f"Error parsing line: {line}")
        return None

    attributes = {}
    if len(fields) > 8:
        for attr in fields[8].split(";"):
            if "=" in attr:
                key, val = attr.split("=", 1)
                attributes[key.strip()] = val.strip()

    try:
        return Annotation(
            seqname=fields[0],
            source=fields[1],
            feature=fields[2],
            start=int(fields[3]),
            end=int(fields[4]),
            score=float(fields[5]) if fields[5] != "." else None,
            strand=Strand(fields[6]),
            frame=Frame(fields[7]),
            attributes=attributes,
        )
    except (ValueError, KeyError) as e:
        logger.debug(f"Error parsing annotation: {line}\n with error: {e}")
        return None


def _index_piece(index: dict[str, array], piece: bytes, offset: int) -> None:
    text = piece.decode("utf-8").strip()
    if not text or text.startswith("#"):
        return
    fields = text.split("\t")
    if len(fields) < 8:
        return
    index.setdefault(fields[0], array("Q")).extend((offset, len(piece)))


def index_gff(gff: BinaryIO) -> dict[str, array]:
    """Map each seqname to the byte offsets and lengths of its GFF lines.

    Only offsets are held in memory, so the annotations can be read back one contig
    at a time. Lines end at \\n or \\r, as they do when a text file is read.

    Args:
        gff: The GFF file, opened in binary mode.

    Returns:
        A dict mapping each seqname to a flat array of (offset, length) pairs.
    """
    index: dict[str, array] = {}
    position = 0
    for raw_line in gff:
        piece_offset = position
        for piece in raw_line.split(b"\r"):
            _index_piece(index, piece, piece_offset)
            piece_offset += len(piece) + 1
        position += len(raw_line)
    return index


def _read_indexed(fd: int, entries: array | None) -> list[Annotation] | None:
    if entries is None:
        return None
    annotations = []
    for i in range(0, len(entries), 2):
        offset, length = entries[i], entries[i + 1]
        data = os.pread(fd, length, offset)
        if len(data) != length:
            raise OSError(
                f"Short read of GFF line at byte {offset}: expected {length} bytes, "
                f"got {len(data)}."
            )
        annotation = parse_gff_line(data.decode("utf-8"))
        if annotation is not None:
            annotations.append(annotation)
    return annotations or None


class ContigAnnotator:
    @staticmethod
    def read_gff(gff: Path) -> dict[str, list[Annotation]]:
        """Parse a GFF3 file into a list of Annotation objects.

        Args:
            gff (Path): The path to the GFF3 file.

        Returns:
            dict[str, list[Annotation]]: A dictionary mapping seqnames to lists of annotations.
        """
        annotations: dict[str, list[Annotation]] = {}

        with open(gff) as f:
            for line in f:
                annotation = parse_gff_line(line)
                if annotation is not None:
                    annotations.setdefault(annotation.seqname, []).append(annotation)

        return annotations

    @staticmethod
    def _merge_annotations(
        existing: list[Annotation] | None,
        new_annotations: list[Annotation] | None,
        overwrite: bool,
    ):
        """Determine which annotations to use for a contig."""
        if overwrite:
            return new_annotations
        if new_annotations is None:
            return existing
        return existing + new_annotations if existing else new_annotations

    def annotate_contigs(
        self, contigs: dict[str, Contig], gff: Path, overwrite: bool = False
    ) -> dict[str, Contig]:
        """
        Annotate contigs with GFF3 annotations.

        Args:
            contigs (dict[str, Contig]): The contigs to annotate.
            gff (Path): The path to the GFF3 file.
            overwrite (bool): Whether to overwrite existing annotations.

        Returns:
            dict[str, Contig]: Contigs with annotations.
        """
        annotations = self.read_gff(gff)

        return {
            contig_id: contig.model_copy(
                update={
                    "annotations": self._merge_annotations(
                        contig.annotations, annotations.get(contig_id), overwrite
                    )
                }
            )
            for contig_id, contig in contigs.items()
        }

    def annotate_store(
        self,
        contig_ids: Iterable[str],
        gff: Path,
        overwrite: bool,
        existing: Callable[[str], list[Annotation] | None],
        target: AnnotationStore,
    ) -> None:
        """
        Write the annotations of each contig to a store, reading the GFF file one
        contig at a time instead of parsing all of it into memory.

        Args:
            contig_ids: IDs of the contigs to annotate.
            gff: Path to the GFF3 file.
            overwrite: Whether to overwrite existing annotations.
            existing: Returns the existing annotations of a contig ID.
            target: Store to write the annotations of every contig ID to.
        """
        with open(gff, "rb") as f:
            index = index_gff(f)
            fd = f.fileno()
            for contig_id in contig_ids:
                new_annotations = _read_indexed(fd, index.get(contig_id))
                target.add_annotations(
                    contig_id,
                    self._merge_annotations(
                        existing(contig_id), new_annotations, overwrite
                    ),
                )

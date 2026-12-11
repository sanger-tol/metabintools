from collections.abc import Iterable

from metabintools.dataclasses.annotation import Annotation
from metabintools.dataclasses.record_store import RecordStore


class AnnotationStore(RecordStore):
    """
    Contig annotations kept as GFF records in a temporary file.

    Each contig's annotations are stored as one block of GFF text. The annotation
    objects can then be dropped, and a bin's GFF is written by copying the blocks of
    its contigs.
    """

    def add_annotations(
        self, contig_id: str, annotations: Iterable[Annotation] | None
    ) -> None:
        text = "".join(
            annotation.to_gff_record() + "\n" for annotation in annotations or []
        )
        self.add(contig_id, text)

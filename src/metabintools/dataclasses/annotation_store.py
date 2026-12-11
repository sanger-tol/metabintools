from pydantic import TypeAdapter

from metabintools.dataclasses.annotation import Annotation
from metabintools.dataclasses.record_store import RecordStore

_ANNOTATIONS_ADAPTER = TypeAdapter(list[Annotation] | None)


class AnnotationStore(RecordStore):
    """
    Contig annotations kept as JSON records in a temporary file.

    Each contig's annotations are stored as one JSON record. The JSON round-trips
    exactly, including nested attributes and the difference between None and an empty
    list. The annotation objects can then be dropped, and read back one contig at a
    time.
    """

    def add_annotations(
        self, contig_id: str, annotations: list[Annotation] | None
    ) -> None:
        text = _ANNOTATIONS_ADAPTER.dump_json(annotations).decode("utf-8")
        self.add(contig_id, text)

    def read_annotations(self, contig_id: str) -> list[Annotation] | None:
        return _ANNOTATIONS_ADAPTER.validate_json(self.read(contig_id))

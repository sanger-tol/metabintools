import re

from metabintools.dataclasses.record_store import RecordStore

_SEQUENCE_PATTERN = re.compile(r"[ACGTN]+")


class SequenceStore(RecordStore):
    """Contig sequences kept in a temporary file. Each sequence is validated on add."""

    def add(self, key: str, text: str) -> None:
        if not isinstance(text, str) or not _SEQUENCE_PATTERN.fullmatch(text):
            raise ValueError(f"Contig {key} has an invalid sequence.")
        super().add(key, text)

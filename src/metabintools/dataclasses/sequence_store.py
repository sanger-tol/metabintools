import re

from metabintools.dataclasses.record_store import RecordStore

_SEQUENCE_PATTERN = re.compile(r"[ACGTN]+")


class SequenceStore(RecordStore):
    """Contig sequences kept in a temporary file. Each sequence is validated on add."""

    def add_sequence(self, contig_id: str, sequence: str) -> None:
        if not isinstance(sequence, str) or not _SEQUENCE_PATTERN.fullmatch(sequence):
            raise ValueError(f"Contig {contig_id} has an invalid sequence.")
        super().add(contig_id, sequence)

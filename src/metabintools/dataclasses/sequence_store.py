import os
import re
import tempfile
from pathlib import Path
from typing import IO, Self

_SEQUENCE_PATTERN = re.compile(r"[ACGTN]+")


class SequenceStore:
    """
    Contig sequences kept in an anonymous temporary file rather than in memory.

    Sequences are appended while a BINS file is read, so only each contig's offset
    is held in memory. The file is unlinked on creation, so it is removed when the
    store is closed or the process exits.

    Call `seal` once all sequences have been added, before reading. After that,
    `read` may be called from several threads at once.
    """

    def __init__(self, directory: Path | None = None):
        self._file: IO[bytes] = tempfile.TemporaryFile(dir=directory or Path.cwd())
        self._index: dict[str, tuple[int, int]] = {}
        self._offset = 0

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *exc_info) -> None:
        self.close()

    def add(self, contig_id: str, sequence: str) -> None:
        if not isinstance(sequence, str) or not _SEQUENCE_PATTERN.fullmatch(sequence):
            raise ValueError(f"Contig {contig_id} has an invalid sequence.")
        data = sequence.encode("ascii")
        self._file.write(data)
        self._index[contig_id] = (self._offset, len(data))
        self._offset += len(data)

    def seal(self) -> None:
        self._file.flush()

    def read(self, contig_id: str) -> str:
        offset, length = self._index[contig_id]
        data = os.pread(self._file.fileno(), length, offset)
        if len(data) != length:
            raise OSError(
                f"Short read for contig {contig_id}: "
                f"expected {length} bytes, got {len(data)}."
            )
        return data.decode("ascii")

    def close(self) -> None:
        self._file.close()

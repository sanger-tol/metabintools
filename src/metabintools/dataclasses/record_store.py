import os
import tempfile
from pathlib import Path
from typing import IO, Self


class RecordStore:
    """
    Text records kept in an anonymous temporary file rather than in memory.

    Records are appended while a BINS file is read, so only each record's offset and
    length are held in memory. The file is unlinked on creation, so it is removed when
    the store is closed or the process exits.

    Call `seal` once all records have been added, before reading. After that, `read`
    may be called from several threads at once.
    """

    def __init__(self, directory: Path | None = None):
        self._file: IO[bytes] = tempfile.TemporaryFile(dir=directory or Path.cwd())
        self._index: dict[str, tuple[int, int]] = {}
        self._offset = 0

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *exc_info) -> None:
        self.close()

    def add(self, key: str, text: str) -> None:
        data = text.encode("utf-8")
        self._file.write(data)
        self._index[key] = (self._offset, len(data))
        self._offset += len(data)

    def seal(self) -> None:
        self._file.flush()

    def size(self, key: str) -> int:
        """Return the length of the record for `key` in bytes."""
        return self._index[key][1]

    def read(self, key: str) -> str:
        offset, length = self._index[key]
        data = os.pread(self._file.fileno(), length, offset)
        if len(data) != length:
            raise OSError(
                f"Short read for {key}: expected {length} bytes, got {len(data)}."
            )
        return data.decode("utf-8")

    def close(self) -> None:
        self._file.close()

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

    Records can be read while more are being added, because `read` flushes pending
    writes first. Once `seal` has been called, `read` may be called from several
    threads at once.
    """

    def __init__(self, directory: Path | None = None):
        # Owned by the store, and closed in close(), so it cannot be a with-block.
        self._file: IO[bytes] = tempfile.TemporaryFile(  # noqa: SIM115
            dir=directory or Path.cwd()
        )
        self._index: dict[str, tuple[int, int]] = {}
        self._offset = 0
        self._dirty = False

    def __enter__(self) -> Self:
        return self

    def __exit__(self, *exc_info) -> None:
        self.close()

    def add(self, key: str, text: str) -> None:
        data = text.encode("utf-8")
        self._file.write(data)
        self._index[key] = (self._offset, len(data))
        self._offset += len(data)
        self._dirty = True

    def seal(self) -> None:
        self._flush()

    def read(self, key: str) -> str:
        if self._dirty:
            self._flush()
        offset, length = self._index[key]
        data = os.pread(self._file.fileno(), length, offset)
        if len(data) != length:
            raise OSError(
                f"Short read for {key}: expected {length} bytes, got {len(data)}."
            )
        return data.decode("utf-8")

    def close(self) -> None:
        self._file.close()

    def _flush(self) -> None:
        self._file.flush()
        self._dirty = False

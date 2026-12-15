import uuid
from collections.abc import Generator
from contextlib import contextmanager
from pathlib import Path


@contextmanager
def atomic_path(path: str | Path) -> Generator[Path]:
    """
    Yield a temporary path beside `path`, which replaces `path` only if the block
    completes. On error the temporary file is removed and any existing file at `path`
    is left unchanged.
    """
    target = Path(path)
    tmp = target.with_name(f".{target.name}.{uuid.uuid4().hex}.tmp")
    try:
        yield tmp
        tmp.replace(target)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def get_extension(file: Path) -> str:
    if file.suffix == ".gz":
        return "".join(file.suffixes[-2:])
    return file.suffix


def get_basename(file: Path | str) -> str:
    if isinstance(file, str):
        file = Path(file)

    name = file.name
    for ext in [".fasta.gz", ".fna.gz", ".fa.gz", ".fasta", ".fna", ".fa"]:
        if name.endswith(ext):
            return name[: -len(ext)]

    return name


def find_binsfiles(directory: Path) -> list[Path]:
    return [
        p
        for p in directory.glob("*")
        if get_extension(p)
        in {".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz"}
    ]

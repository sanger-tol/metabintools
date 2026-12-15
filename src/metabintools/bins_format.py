"""Encoding and decoding of BINS 1.0 lines.

A BINS file is zstd-compressed UTF-8 text, one record per line, in this order:

- header lines (`@HD`, then one `@PG` per program call)
- `BIN` lines
- `CONTIG` lines
- `ANNOT` lines, grouped by contig in CONTIG order

Data lines are `RECORD<TAB>key=value<TAB>...`. Keys are unique within a line, and
unknown keys are ignored. Lists and dicts are stored as JSON in a single value. Tabs
and line breaks are not allowed in any string value, so they cannot break a line.
"""

import json
import re
from collections.abc import Iterable
from datetime import UTC, datetime
from enum import Enum
from importlib.metadata import version
from typing import Any

from pydantic import BaseModel

from metabintools.dataclasses.annotation import Annotation
from metabintools.dataclasses.bin import Bin
from metabintools.dataclasses.bin_statistics import BinStatistics
from metabintools.dataclasses.bin_taxonomy import BinTaxonomy
from metabintools.dataclasses.contig import Contig

FORMAT_VERSION = "1.0"
RECORD_TYPES = ("BIN", "CONTIG", "ANNOT")

BIN_REQUIRED = ("id", "import_name", "group", "contigs")
STATISTICS_KEYS: tuple[str, ...] = tuple(BinStatistics.model_fields)
TAXONOMY_KEYS: tuple[str, ...] = tuple(BinTaxonomy.model_fields)
CONTIG_REQUIRED = ("id", "header", "sequence_length")
ANNOTATION_REQUIRED = (
    "contig",
    "seqname",
    "source",
    "feature",
    "start",
    "end",
    "strand",
    "frame",
)

_FORBIDDEN = re.compile(r"[\t\r\n]")
_PROGRAM_ID = re.compile(r"metabintools-(\d+)")


class BinsFormatError(ValueError):
    """A BINS file does not follow the BINS 1.0 format."""


def _check_text(text: str) -> str:
    if _FORBIDDEN.search(text):
        raise ValueError(f"Value may not contain a tab or line break: {text!r}")
    return text


def _check_nested(value: Any) -> None:
    if isinstance(value, str):
        _check_text(value)
    elif isinstance(value, dict):
        for key, item in value.items():
            _check_nested(key)
            _check_nested(item)
    elif isinstance(value, list):
        for item in value:
            _check_nested(item)


def _json_cell(value: Any) -> str:
    _check_nested(value)
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"))


def _value(value: Any) -> str | None:
    """Encode a scalar as text. None means the key is left out of the line."""
    if value is None:
        return None
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, Enum):
        value = value.value
    if isinstance(value, float):
        return repr(value)
    return _check_text(str(value))


def _line(record: str, pairs: Iterable[tuple[str, str | None]]) -> str:
    return "\t".join(
        [record, *(f"{key}={value}" for key, value in pairs if value is not None)]
    )


def _model_pairs(model: BaseModel | None, keys: tuple[str, ...]):
    if model is None:
        return []
    return [(key, _value(getattr(model, key))) for key in keys]


def format_header() -> str:
    return f"@HD\tVN:{FORMAT_VERSION}"


def parse_tags(line: str) -> dict[str, str]:
    """Parse the TAG:VALUE fields of a header line, after its record type."""
    tags: dict[str, str] = {}
    for field in line.split("\t")[1:]:
        tag, sep, value = field.partition(":")
        if not sep or len(tag) != 2:
            raise ValueError(f"Malformed header field {field!r}.")
        if tag in tags:
            raise ValueError(f"Duplicate header field {tag}.")
        tags[tag] = value
    return tags


def _program_line(tags: list[tuple[str, str]]) -> str:
    return "\t".join(
        ["@PG", *(f"{tag}:{_FORBIDDEN.sub(' ', value)}" for tag, value in tags)]
    )


def format_program(previous: list[str], argv: list[str]) -> str:
    """Return an `@PG` line for this program call, chained after the previous ones.

    The ID is one more than the highest `metabintools-N` in use, so IDs follow the
    order of the DT timestamps. PP points at the last existing `@PG` line.
    """
    ids = [parse_tags(line)["ID"] for line in previous]
    numbers = [int(m.group(1)) for m in map(_PROGRAM_ID.fullmatch, ids) if m]
    timestamp = datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")

    tags = [
        ("ID", f"metabintools-{max(numbers, default=0) + 1}"),
        ("PN", "metabintools"),
        ("VN", version("metabintools")),
        ("DT", timestamp),
    ]
    if ids:
        tags.append(("PP", ids[-1]))
    tags.append(("CL", " ".join(argv)))
    return _program_line(tags)


def merge_program_lines(inputs: list[list[str]]) -> list[str]:
    """Combine the `@PG` lines of several files into one history.

    Identical lines are the same program call, so each is kept once. The lines are
    sorted by DT, with lines that have no DT first, and renumbered to match. PP is
    rewritten to the new ID, looked up in the input the line came from, because each
    file numbers its own lines.
    """
    unique = list(dict.fromkeys(line for lines in inputs for line in lines))
    ordered = sorted(unique, key=lambda line: parse_tags(line).get("DT", ""))
    new_ids = {line: f"metabintools-{n}" for n, line in enumerate(ordered, start=1)}

    rewritten: dict[str, str] = {}
    for lines in inputs:
        new_id_of = {parse_tags(line)["ID"]: new_ids[line] for line in lines}
        for line in lines:
            if line in rewritten:
                continue
            tags = parse_tags(line)
            tags["ID"] = new_ids[line]
            if "PP" in tags:
                tags["PP"] = new_id_of[tags["PP"]]
            rewritten[line] = _program_line(list(tags.items()))
    return [rewritten[line] for line in ordered]


def format_bin(bin: Bin) -> str:
    pairs = [
        ("id", _value(bin.id)),
        ("import_name", _value(bin.import_name)),
        ("group", _value(bin.group)),
        ("contigs", _json_cell(bin.contigs)),
        *_model_pairs(bin.statistics, STATISTICS_KEYS),
        *_model_pairs(bin.taxonomy, TAXONOMY_KEYS),
    ]
    return _line("BIN", pairs)


def format_contig(contig_id: str, contig: Contig, sequence: str | None) -> str:
    pairs = [
        ("id", _value(contig_id)),
        ("header", _value(contig.header)),
        ("sequence_length", _value(contig.sequence_length)),
        ("topology", _value(contig.topology)),
        ("coverage", _value(contig.coverage)),
        ("gc", _value(contig.gc)),
        ("sequence", _value(sequence)),
    ]
    return _line("CONTIG", pairs)


def format_annotation(contig_id: str, annotation: Annotation) -> str:
    pairs = [
        ("contig", _value(contig_id)),
        ("seqname", _value(annotation.seqname)),
        ("source", _value(annotation.source)),
        ("feature", _value(annotation.feature)),
        ("start", _value(annotation.start)),
        ("end", _value(annotation.end)),
        ("strand", _value(annotation.strand)),
        ("frame", _value(annotation.frame)),
        ("score", _value(annotation.score)),
        ("attributes", _json_cell(annotation.attributes)),
    ]
    return _line("ANNOT", pairs)


def parse_line(text: str) -> tuple[str, dict[str, str]]:
    """Split a data line into its record type and key=value fields."""
    record, *pairs = text.split("\t")
    if record not in RECORD_TYPES:
        raise ValueError(f"Unknown line type {record!r}.")

    fields: dict[str, str] = {}
    for pair in pairs:
        key, sep, value = pair.partition("=")
        if not sep or not key:
            raise ValueError(f"Field {pair!r} is not in key=value form.")
        if key in fields:
            raise ValueError(f"Duplicate field {key!r}.")
        fields[key] = value
    return record, fields


def require_fields(record: str, fields: dict[str, str], keys: tuple[str, ...]) -> None:
    missing = [key for key in keys if key not in fields]
    if missing:
        raise ValueError(f"{record} line is missing {', '.join(missing)}.")


def bin_from_fields(fields: dict[str, str]) -> Bin:
    require_fields("BIN", fields, BIN_REQUIRED)
    statistics = {key: fields[key] for key in STATISTICS_KEYS if key in fields}
    taxonomy = {key: fields[key] for key in TAXONOMY_KEYS if key in fields}
    return Bin.model_validate(
        {
            "id": fields["id"],
            "import_name": fields["import_name"],
            "group": fields["group"],
            "contigs": json.loads(fields["contigs"]),
            "statistics": statistics or None,
            "taxonomy": taxonomy or None,
        }
    )


def contig_from_fields(fields: dict[str, str], sequence: str | None) -> Contig:
    """Build a Contig. The sequence is passed separately, so it can be validated and
    then kept or dropped by the caller."""
    require_fields("CONTIG", fields, CONTIG_REQUIRED)
    data: dict[str, Any] = {
        "id": fields["id"],
        "header": fields["header"],
        "sequence_length": fields["sequence_length"],
        "sequence": sequence,
    }
    for key in ("topology", "coverage", "gc"):
        if key in fields:
            data[key] = fields[key]
    return Contig.model_validate(data)


def annotation_from_fields(fields: dict[str, str]) -> Annotation:
    require_fields("ANNOT", fields, ANNOTATION_REQUIRED)
    data: dict[str, Any] = {
        key: fields[key] for key in ANNOTATION_REQUIRED if key != "contig"
    }
    if "score" in fields:
        data["score"] = fields["score"]
    data["attributes"] = json.loads(fields.get("attributes", "{}"))
    return Annotation.model_validate(data)

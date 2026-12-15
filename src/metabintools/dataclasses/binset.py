import io
from collections.abc import Iterator
from enum import IntEnum
from itertools import chain
from pathlib import Path
from typing import IO, Any, cast

import zstandard as zstd
from loguru import logger
from pydantic import BaseModel, Field, field_validator

from metabintools.bins_format import (
    ANNOTATION_REQUIRED,
    CONTIG_REQUIRED,
    FORMAT_VERSION,
    BinsFormatError,
    annotation_from_fields,
    bin_from_fields,
    contig_from_fields,
    parse_line,
    parse_tags,
    require_fields,
)
from metabintools.dataclasses.annotation import Annotation
from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.bin import Bin
from metabintools.dataclasses.contig import Contig
from metabintools.dataclasses.sequence_store import SequenceStore
from metabintools.enums import CoverageTool, QualityTool
from metabintools.import_data.annotation import ContigAnnotator
from metabintools.import_data.binset import parse_fasta_bins
from metabintools.import_data.coverage import CoverageReader
from metabintools.import_data.quality import QualityReader
from metabintools.import_data.taxonomy import TaxonomyReader
from metabintools.operations.rename import rename_bins as apply_rename_bins
from metabintools.query.query_parser import parse_filter_query

ZSTD_MAGIC = b"\x28\xb5\x2f\xfd"


def _check_tags(record: str, tags: dict[str, str], allowed: set[str]) -> None:
    unknown = sorted(set(tags) - allowed)
    if unknown:
        raise ValueError(f"Unknown {record} tag {unknown[0]}.")


def _decode_line(raw: bytes) -> str:
    text = raw.removesuffix(b"\n")
    if b"\r" in text:
        raise ValueError("Lines must not contain carriage returns.")
    return text.decode("utf-8")


def _open_lines(file: IO) -> io.BufferedReader:
    """Return the lines of a BINS file, decompressed if needed, after checking @HD."""
    buffered = (
        file
        if isinstance(file, io.BufferedReader)
        else io.BufferedReader(cast(Any, file))
    )

    if buffered.peek(4)[:4] == ZSTD_MAGIC:
        source = io.BufferedReader(
            cast(Any, zstd.ZstdDecompressor().stream_reader(buffered))
        )
    else:
        source = buffered

    if source.peek(4)[:4] != b"@HD\t":
        raise BinsFormatError(
            "Not a BINS 1.0 file: the first line must be an @HD header."
        )
    return source


class _Section(IntEnum):
    HEADER = 0
    BIN = 1
    CONTIG = 2
    ANNOT = 3


class _BinsFileReader:
    """Parse BINS 1.0 lines one at a time, building the contigs and bins as it goes."""

    def __init__(
        self,
        include_sequences: bool,
        sequence_store: SequenceStore | None,
        include_annotations: bool,
        annotation_store: AnnotationStore | None,
    ):
        self.include_sequences = include_sequences
        self.sequence_store = sequence_store
        self.include_annotations = include_annotations
        self.annotation_store = annotation_store
        self.program_lines: list[str] = []
        self._program_ids: set[str] = set()
        self.bins: list[Bin] = []
        self.contigs: dict[str, Contig] = {}
        self._positions: dict[str, int] = {}
        self._last_position = -1
        self._group_owner: str | None = None
        self._group: list[Annotation] = []
        self._annotated: set[str] = set()
        self._last_length: int | None = None
        self.line_number = 0
        self._section = _Section.HEADER

    def feed(self, raw: bytes) -> None:
        self.line_number += 1
        try:
            line = _decode_line(raw)
            if line.startswith("@"):
                self._header(line)
            else:
                self._data(line)
        except ValueError as e:
            raise BinsFormatError(f"Line {self.line_number}: {e}") from e

    def finish(self) -> None:
        self._close_group()
        if self.annotation_store is not None:
            for contig_id in self.contigs:
                if contig_id not in self._annotated:
                    self.annotation_store.add_annotations(contig_id, None)
            self.annotation_store.seal()
        if self.sequence_store is not None:
            self.sequence_store.seal()

    def _header(self, line: str) -> None:
        if self._section is not _Section.HEADER:
            raise ValueError(
                "Header lines must come before BIN, CONTIG and ANNOT lines."
            )
        record = line.split("\t", 1)[0]
        tags = parse_tags(line)
        if record == "@HD":
            if self.line_number != 1:
                raise ValueError("@HD must be the first line.")
            _check_tags(record, tags, {"VN"})
            if tags.get("VN") != FORMAT_VERSION:
                raise ValueError(
                    f"Expected BINS version {FORMAT_VERSION}, found {tags.get('VN')!r}."
                )
        elif record == "@PG":
            _check_tags(record, tags, {"ID", "PN", "VN", "DT", "PP", "CL"})
            if "ID" not in tags:
                raise ValueError("@PG line has no ID.")
            if tags["ID"] in self._program_ids:
                raise ValueError(f"Duplicate @PG ID {tags['ID']}.")
            if "PP" in tags and tags["PP"] not in self._program_ids:
                raise ValueError(
                    f"@PG {tags['ID']} has PP {tags['PP']}, which is not an earlier "
                    "@PG line."
                )
            self._program_ids.add(tags["ID"])
            self.program_lines.append(line)
        else:
            raise ValueError(f"Unknown header record {record!r}.")

    def _data(self, line: str) -> None:
        record, fields = parse_line(line)
        if record == "BIN":
            self._enter(_Section.BIN)
            self.bins.append(bin_from_fields(fields))
        elif record == "CONTIG":
            self._enter(_Section.CONTIG)
            self._add_contig(fields)
        else:
            self._enter(_Section.ANNOT)
            self._add_annotation(fields)

    def _enter(self, section: _Section) -> None:
        if section < self._section:
            raise ValueError(
                f"{section.name} lines must come before {self._section.name} lines."
            )
        self._section = section

    def _add_contig(self, fields: dict[str, str]) -> None:
        require_fields("CONTIG", fields, CONTIG_REQUIRED)
        contig_id = fields["id"]
        if contig_id in self._positions:
            raise ValueError(f"Duplicate contig {contig_id}.")

        sequence = fields.get("sequence")
        if sequence is None and (
            self.include_sequences or self.sequence_store is not None
        ):
            raise ValueError(f"Contig {contig_id} has no sequence.")

        if self.sequence_store is not None and sequence is not None:
            self.sequence_store.add_sequence(contig_id, sequence)

        # Built with the sequence so gc is computed from it, then dropped if unwanted.
        contig = contig_from_fields(fields, sequence)
        if self._last_length is not None and contig.sequence_length > self._last_length:
            raise ValueError(
                "CONTIG lines must be sorted by sequence_length, longest first; "
                f"contig {contig_id} is longer than the contig before it."
            )
        self._last_length = contig.sequence_length

        if self.sequence_store is not None or not self.include_sequences:
            contig = contig.model_copy(update={"sequence": None})
        self._positions[contig_id] = len(self._positions)
        self.contigs[contig_id] = contig

    def _add_annotation(self, fields: dict[str, str]) -> None:
        require_fields("ANNOT", fields, ANNOTATION_REQUIRED)
        owner = fields["contig"]
        if owner != self._group_owner:
            if owner not in self._positions:
                raise ValueError(f"Annotation refers to unknown contig {owner}.")
            position = self._positions[owner]
            if position <= self._last_position:
                raise ValueError(
                    f"Annotations of contig {owner} are not grouped in CONTIG order."
                )
            self._close_group()
            self._group_owner = owner
            self._last_position = position

        annotation = annotation_from_fields(fields)
        if self.include_annotations:
            self._group.append(annotation)

    def _close_group(self) -> None:
        if self._group_owner is None or not self.include_annotations:
            return
        if self.annotation_store is not None:
            self.annotation_store.add_annotations(self._group_owner, self._group)
            self._annotated.add(self._group_owner)
        else:
            contig = self.contigs[self._group_owner]
            self.contigs[self._group_owner] = contig.model_copy(
                update={"annotations": self._group}
            )
        self._group = []


def sort_bins(bins: list[Bin]) -> list[Bin]:
    """Sort bins by total length, longest first."""
    return sorted(
        bins,
        key=lambda bin: (
            bin.statistics.length if bin.statistics and bin.statistics.length else 0
        ),
        reverse=True,
    )


def select_bins(bins: list[Bin], query: str) -> list[Bin]:
    """Return the bins matching a filter query, longest first."""
    filter_func = parse_filter_query(query)
    return sort_bins([bin for bin in bins if filter_func(bin)])


class BinsStream:
    """Read the header and BIN lines of a BINS file, stopping at the first CONTIG line.

    Operations that only need bins use `bins`. Operations that copy contigs and
    annotations use `contig_lines`, which checks only the record type and owner ID of
    each line, so no Contig or Annotation objects are built.
    """

    def __init__(self, file: IO):
        self._reader = _BinsFileReader(
            include_sequences=False,
            sequence_store=None,
            include_annotations=False,
            annotation_store=None,
        )
        self._rest: Iterator[bytes]
        lines = iter(_open_lines(file))
        for raw in lines:
            if raw.split(b"\t", 1)[0].rstrip(b"\r\n") in (b"CONTIG", b"ANNOT"):
                self._rest = chain([raw], lines)
                break
            self._reader.feed(raw)
        else:
            self._rest = iter(())

    @property
    def program_lines(self) -> list[str]:
        return self._reader.program_lines

    @property
    def bins(self) -> list[Bin] | None:
        return self._reader.bins or None

    def contig_lines(self) -> Iterator[tuple[str, str, str]]:
        """Yield each remaining line as (record, owner, line).

        The owner is the contig ID for CONTIG lines, and the annotated contig for ANNOT
        lines. Other contents are not checked, so the lines can be copied unchanged.
        """
        for raw in self._rest:
            self._reader.line_number += 1
            try:
                line = _decode_line(raw)
                record, fields = parse_line(line)
                if record == "BIN":
                    raise ValueError(
                        "BIN lines must come before CONTIG and ANNOT lines."
                    )
                owner_key = "id" if record == "CONTIG" else "contig"
                require_fields(record, fields, (owner_key,))
                item = (record, fields[owner_key], line)
            except ValueError as e:
                raise BinsFormatError(f"Line {self._reader.line_number}: {e}") from e
            yield item


class BinSet(BaseModel):
    contigs: dict[str, Contig] = Field(..., description="Contigs in the assembly.")
    bins: list[Bin] | None = Field(None, description="Bins in the set.")
    program_lines: list[str] = Field(
        default_factory=list,
        description="Raw @PG header lines of the program calls that wrote this set.",
    )

    @property
    def bin_contig_ids(self) -> set[str]:
        """Get the set of all contig IDs in the bins."""
        if self.bins is None:
            return set()
        return {contig_id for bin in self.bins for contig_id in bin.contigs}

    @property
    def assembly_contig_ids(self) -> set[str]:
        """Get the set of all contig IDs in the assembly."""
        return {contig for contig in self.contigs}

    @field_validator("bins")
    def validate_bin_contigs(cls, bins, info):
        """Validate that all bin contigs are present in the assembly."""
        if "contigs" not in info.data:
            return bins
        assembly_ids = {c for c in info.data["contigs"]}
        if bins:
            for bin in bins:
                missing = set(bin.contigs) - assembly_ids
                if missing:
                    raise ValueError(
                        f"Bin {bin.id} references missing contigs: {missing}"
                    )
        return bins

    @classmethod
    def read_binsfile(
        cls,
        file: IO,
        include_sequences: bool = True,
        sequence_store: SequenceStore | None = None,
        include_annotations: bool = True,
        annotation_store: AnnotationStore | None = None,
    ) -> "BinSet":
        """
        Read a BinSet from a binary stream, automatically detecting zstd compression.

        The file is read one line at a time, so the full file is never held in memory.

        Args:
            file: Binary input stream (file-like object)
            include_sequences: Whether to keep contig sequences. When False, sequences
                are discarded while parsing and `Contig.sequence` is None.
            sequence_store: If given, each contig's sequence is written to this store
                instead of being kept on the contig. Requires include_sequences=False.
            include_annotations: Whether to keep contig annotations. When False, they
                are skipped while parsing and `Contig.annotations` is None, so `trnas`
                and the rRNA flags are empty.
            annotation_store: If given, each contig's annotations are written to this
                store as JSON instead of being kept on the contig. Requires
                include_annotations=True.

        Returns:
            BinSet instance

        Raises:
            ValueError: If include_sequences is True and a contig has no sequence,
                if a sequence_store is given together with include_sequences, or if
                an annotation_store is given together with include_annotations=False
            BinsFormatError: If the file is not a BINS 1.0 file, or a line is invalid
                or out of order
            zstd.ZstdError: If the zstd data is corrupt
        """
        if sequence_store is not None and include_sequences:
            raise ValueError("sequence_store requires include_sequences=False.")
        if annotation_store is not None and not include_annotations:
            raise ValueError("annotation_store requires include_annotations=True.")

        source = _open_lines(file)

        reader = _BinsFileReader(
            include_sequences,
            sequence_store,
            include_annotations,
            annotation_store,
        )
        for raw in source:
            reader.feed(raw)
        reader.finish()

        return cls(
            contigs=reader.contigs,
            bins=reader.bins or None,
            program_lines=reader.program_lines,
        )

    def _update_binset(self, bins: list[Bin] | None) -> "BinSet":
        """Update the binset with a new list of bins, sorted by length.

        Args:
            bins: A list of bins to update the binset with, or None

        Returns:
            A new BinSet with the bins sorted by total length (longest first).
        """
        if bins is None:
            return self.model_copy(update={"bins": None})

        return self.model_copy(update={"bins": sort_bins(bins)})

    def _update_contigs(self, contigs: dict[str, Contig]) -> "BinSet":
        """Update the binset with a new dict of contigs, sorted by length.

        Args:
            contigs: A dict of contig ID to Contig to update the binset with

        Returns:
            A new BinSet with the contigs sorted by sequence length (longest first).
        """
        sorted_contigs = dict(
            sorted(
                contigs.items(),
                key=lambda item: (
                    item[1].sequence_length if item[1].sequence_length else 0
                ),
                reverse=True,
            )
        )
        return self.model_copy(update={"contigs": sorted_contigs})

    def _sort_all(self) -> "BinSet":
        """Sort both contigs and bins by length in a single operation.

        Returns:
            A new BinSet with contigs and bins sorted by length (longest first).
        """
        sorted_contigs = dict(
            sorted(
                self.contigs.items(),
                key=lambda item: (
                    item[1].sequence_length if item[1].sequence_length else 0
                ),
                reverse=True,
            )
        )

        sorted_bins = None if self.bins is None else sort_bins(self.bins)

        return self.model_copy(update={"contigs": sorted_contigs, "bins": sorted_bins})

    def add_contig_annotations(
        self,
        gff: Path,
        overwrite: bool = False,
        annotations: AnnotationStore | None = None,
        target: AnnotationStore | None = None,
    ) -> "BinSet":
        """Annotate the contigs in the BinSet with the given GFF file.

        Args:
            gff: Path to the GFF file
            overwrite: Whether to overwrite existing annotations
            annotations: Store to read existing annotations from. If None, each
                contig's `annotations` is used. Only used with target.
            target: If given, the annotations are written to this store, one contig at
                a time, instead of being kept on the contigs.

        Returns:
            BinSet: A new BinSet with annotated contigs sorted by length
        """
        if target is None:
            new_contigs = ContigAnnotator().annotate_contigs(
                self.contigs, gff, overwrite
            )
            return self._update_contigs(new_contigs)

        existing = (
            annotations.read_annotations
            if annotations is not None
            else lambda contig_id: self.contigs[contig_id].annotations
        )
        ContigAnnotator().annotate_store(
            self.contigs.keys(), gff, overwrite, existing, target
        )
        return self._update_contigs(self.contigs)

    def add_bins_from_fasta(
        self,
        fasta: list[Path],
        group: str,
        binsplit_separator: str | None,
        annotations: AnnotationStore | None = None,
    ) -> "BinSet":
        """Add bins from a FASTA file to the BinSet.

        Args:
            fasta: List of paths to FASTA files
            group: Group name for the bins
            rename_prefix: Prefix to use for renaming contigs
            binsplit_separator: Separator to use for splitting contigs
            annotations: Store to read contig annotations from for the statistics. If
                None, each contig's `annotations` is used.

        Returns:
            A new BinSet with the bins added and sorted by length
        """
        out_bins = [] if self.bins is None else self.bins
        new_bins = parse_fasta_bins(
            fasta, group, self.contigs, binsplit_separator, annotations=annotations
        )
        return self._update_binset(out_bins + new_bins)

    def add_contig_coverage(
        self,
        coverage_file: Path,
        coverage_tool: CoverageTool,
        column_regex: str,
    ) -> "BinSet":
        """Add coverage data to the BinSet from a coverage file.

        Args:
            coverage_file: Path to the coverage file
            coverage_tool: Tool used to generate the coverage file

        Returns:
            A new BinSet with the coverage data added and contigs sorted by length
        """
        new_contigs = CoverageReader().add_coverage(
            contigs=self.contigs,
            coverage_file=coverage_file,
            coverage_tool=coverage_tool,
            column_regex=column_regex,
        )
        return self._update_contigs(new_contigs)

    def add_bin_quality_scores(
        self, quality_file: Path, qc_tool: QualityTool
    ) -> "BinSet":
        if self.bins is None:
            logger.warning("No bins to add quality scores to.")
            return self

        new_bins = QualityReader().add_quality_scores(
            bins=self.bins,
            quality_file=quality_file,
            qc_tool=qc_tool,
        )
        return self._update_binset(new_bins)

    def add_bin_taxonomy(
        self, taxonomy_file: Path, taxonomy_source: str | None
    ) -> "BinSet":
        if self.bins is None:
            logger.warning("No bins to add taxonomy to.")
            return self

        new_bins = TaxonomyReader().add_taxonomy(
            bins=self.bins,
            taxonomy_file=taxonomy_file,
            taxonomy_source=taxonomy_source,
        )
        return self._update_binset(new_bins)

    def filter_bins(self, query: str) -> "BinSet":
        if self.bins is None:
            return self.model_copy(update={"bins": None})

        return self._update_binset(select_bins(self.bins, query))

    def rename_bins(self, template: str) -> "BinSet":
        """Rename bins using a template with field name injection.

        Template placeholders are replaced with bin field values. If multiple bins
        end up with the same name, numeric suffixes are appended (_1, _2, etc.).

        Args:
            template: A template string with field placeholders like "bin_{taxon_name}"
                     Available placeholders: id, group, completeness, contamination,
                     phylum, taxon_name, and other bin/statistics/taxonomy fields.

        Returns:
            A new BinSet with renamed bins sorted by length

        Raises:
            ValueError: If the template contains invalid field references

        Examples:
            binset.rename_bins("bin_{taxon_name}")
            # Returns: bin_Bacteroides sp., bin_Firmicutes sp., etc.

            binset.rename_bins("bin_{group}_{id}")
            # Returns: bin_group1_original_id, etc.
        """
        if self.bins is None:
            logger.warning("No bins to rename!")
            return self

        renamed_bins = apply_rename_bins(self.bins, template)
        return self._update_binset(renamed_bins)

    def remove_unreferenced_contigs(self) -> "BinSet":
        """Remove contigs not used by any bin. The remaining contigs keep their order."""
        bin_contig_ids = self.bin_contig_ids
        output_contigs = {
            contig_id: contig
            for contig_id, contig in self.contigs.items()
            if contig_id in bin_contig_ids
        }
        return self.model_copy(update={"contigs": output_contigs})

    def update_statistics(self, annotations: AnnotationStore | None = None) -> "BinSet":
        """Update the statistics for each bin in the BinSet.

        Args:
            annotations: Store to read contig annotations from for the statistics. If
                None, each contig's `annotations` is used.

        Returns:
            A new BinSet instance with updated bin statistics and sorted by length.
        """
        if self.bins is None:
            return self.model_copy()

        updated_bins = [
            bin.update_statistics(self.contigs, annotations=annotations)
            for bin in self.bins
        ]
        return self._update_binset(updated_bins)

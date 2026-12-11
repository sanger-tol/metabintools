import io
from collections.abc import Iterator
from pathlib import Path
from typing import IO, Any, cast

import ijson
import zstandard as zstd
from loguru import logger
from pydantic import BaseModel, Field, field_validator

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


def _skip_value(event: str, events: Iterator[tuple[str, str, Any]]) -> None:
    """Consume the events of a value without building it."""
    if event not in ("start_map", "start_array"):
        return
    depth = 1
    for _, item_event, _ in events:
        if item_event in ("start_map", "start_array"):
            depth += 1
        elif item_event in ("end_map", "end_array"):
            depth -= 1
            if depth == 0:
                return


def _build_value(
    event: str,
    value: Any,
    events: Iterator[tuple[str, str, Any]],
    skip_keys: frozenset[str] = frozenset(),
) -> Any:
    """Build a Python object from an ijson event, consuming events up to its end.

    skip_keys only applies to the top-level map. Those values are consumed without
    being built.
    """
    if event == "start_map":
        obj: dict[str, Any] = {}
        for _, map_event, key in events:
            if map_event == "end_map":
                return obj
            _, value_event, item = next(events)
            if key in skip_keys:
                _skip_value(value_event, events)
            else:
                obj[key] = _build_value(value_event, item, events)
    if event == "start_array":
        arr: list[Any] = []
        for _, array_event, item in events:
            if array_event == "end_array":
                return arr
            arr.append(_build_value(array_event, item, events))
    return value


def _read_contigs(
    events: Iterator[tuple[str, str, Any]],
    include_sequences: bool,
    sequence_store: SequenceStore | None,
    include_annotations: bool,
    annotation_store: AnnotationStore | None,
) -> dict[str, Contig]:
    """Read the contigs map one contig at a time, so each sequence and annotation set
    is validated and then kept, moved to its store, or dropped before the next contig
    is parsed."""
    skip_keys = frozenset() if include_annotations else frozenset({"annotations"})
    contigs: dict[str, Contig] = {}
    for _, event, contig_id in events:
        if event == "end_map":
            return contigs
        _, value_event, value = next(events)
        raw = _build_value(value_event, value, events, skip_keys)
        if isinstance(raw, dict):
            sequence = raw.pop("sequence", None)
            if sequence is None and (include_sequences or sequence_store is not None):
                raise ValueError(f"Contig {contig_id} has no sequence.")
            if sequence_store is not None:
                sequence_store.add(contig_id, sequence)
            if sequence_store is not None or include_sequences:
                raw["sequence"] = sequence
        contig = Contig.model_validate(raw)
        # Validated with the sequence so gc is computed from it, then dropped.
        update: dict[str, None] = {}
        if sequence_store is not None:
            update["sequence"] = None
        if annotation_store is not None:
            annotation_store.add_annotations(contig_id, contig.annotations)
            update["annotations"] = None
        if update:
            contig = contig.model_copy(update=update)
        contigs[contig_id] = contig
    return contigs


class BinSet(BaseModel):
    contigs: dict[str, Contig] = Field(..., description="Contigs in the assembly.")
    bins: list[Bin] | None = Field(None, description="Bins in the set.")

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

        The JSON is parsed incrementally, one contig at a time, so the full document
        is never held in memory.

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
            ijson.JSONError: If the JSON is malformed
            zstd.ZstdError: If the zstd data is corrupt
        """
        if sequence_store is not None and include_sequences:
            raise ValueError("sequence_store requires include_sequences=False.")
        if annotation_store is not None and not include_annotations:
            raise ValueError("annotation_store requires include_annotations=True.")

        buffered = (
            file
            if isinstance(file, io.BufferedReader)
            else io.BufferedReader(cast(Any, file))
        )

        if buffered.peek(4)[:4] == ZSTD_MAGIC:
            source = zstd.ZstdDecompressor().stream_reader(buffered)
        else:
            source = buffered

        events = ijson.parse(source, use_float=True)
        next(events)
        fields: dict[str, Any] = {}
        for _, event, key in events:
            if event == "end_map":
                break
            _, value_event, value = next(events)
            if key == "contigs" and value_event == "start_map":
                fields["contigs"] = _read_contigs(
                    events,
                    include_sequences,
                    sequence_store,
                    include_annotations,
                    annotation_store,
                )
            else:
                fields[key] = _build_value(value_event, value, events)

        if sequence_store is not None:
            sequence_store.seal()
        if annotation_store is not None:
            annotation_store.seal()
        return cls(**fields)

    def _update_binset(self, bins: list[Bin] | None) -> "BinSet":
        """Update the binset with a new list of bins, sorted by length.

        Args:
            bins: A list of bins to update the binset with, or None

        Returns:
            A new BinSet with the bins sorted by total length (longest first).
        """
        if bins is None:
            return self.model_copy(update={"bins": None})

        sorted_bins = sorted(
            bins,
            key=lambda bin: (
                bin.statistics.length if bin.statistics and bin.statistics.length else 0
            ),
            reverse=True,
        )
        return self.model_copy(update={"bins": sorted_bins})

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

        if self.bins is None:
            sorted_bins = None
        else:
            sorted_bins = sorted(
                self.bins,
                key=lambda bin: (
                    bin.statistics.length
                    if bin.statistics and bin.statistics.length
                    else 0
                ),
                reverse=True,
            )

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

        filter_func = parse_filter_query(query)
        filtered_bins = [bin for bin in self.bins if filter_func(bin)]
        return self._update_binset(filtered_bins)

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
        """Trim the BinSet to remove contigs not used by any bin."""
        bin_contig_ids = self.bin_contig_ids
        output_contigs = {
            contig_id: contig
            for contig_id, contig in self.contigs.items()
            if contig_id in bin_contig_ids
        }
        return self._update_contigs(output_contigs)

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

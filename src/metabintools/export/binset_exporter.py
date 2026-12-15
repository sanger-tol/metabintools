import csv
import sys
from collections.abc import Generator, Iterable, Iterator
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, nullcontext
from pathlib import Path
from typing import IO

import click
import zstandard as zstd
from loguru import logger

from metabintools.bin_utils import atomic_path
from metabintools.bins_format import (
    format_annotation,
    format_bin,
    format_contig,
    format_header,
    format_program,
)
from metabintools.dataclasses.annotation import Annotation
from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.bin import Bin
from metabintools.dataclasses.contig import Contig
from metabintools.dataclasses.sequence_store import SequenceStore


def write_lines(
    file: IO,
    lines: Iterable[str],
    compress: bool = False,
    level: int = 3,
) -> None:
    """
    Write BINS lines to a binary stream, one line at a time, optionally compressing
    them with zstd.

    Args:
        file: Binary output stream (file-like object)
        lines: The lines to write, without trailing newlines
        compress: Whether to compress the output
        level: Compression level (default: 3)
    """
    sink = (
        zstd.ZstdCompressor(level=level).stream_writer(file, closefd=False)
        if compress
        else nullcontext(file)
    )
    with sink as out:
        for line in lines:
            out.write(f"{line}\n".encode())

    file.flush()


@contextmanager
def open_output(path: str) -> Generator[IO[bytes]]:
    """
    Yield a binary stream for writing a BINS file.

    Output is written to a temporary file beside `path`, which replaces `path` only
    if the block completes. On error the temporary file is removed and any existing
    file at `path` is left unchanged. Stdout ("-") is written directly, so after an
    error it may hold partial output.
    """
    if path == "-":
        yield sys.stdout.buffer
        return

    with atomic_path(path) as tmp, tmp.open("xb") as out:
        yield out


def header_and_bin_lines(
    program_lines: list[str], bins: list[Bin] | None
) -> Iterator[str]:
    """
    Yield the header, `@PG` and BIN lines, which come before the CONTIG lines.

    A new `@PG` line recording this program call is appended to the header.
    """
    yield format_header()
    yield from program_lines
    yield format_program(program_lines, sys.argv)

    for bin in bins or []:
        yield format_bin(bin)


class BinSetExporter:
    def __init__(
        self,
        binset,
        sequences: SequenceStore | None = None,
        annotations: AnnotationStore | None = None,
    ):
        self.binset = binset
        self.sequences = sequences
        self.annotations = annotations

    def write_binsfile(self, file: IO, compress: bool = False, level: int = 3):
        """
        Write the BinSet to a binary stream in BINS 1.0 format, optionally compressing
        it with zstd.

        The file is streamed one line at a time, so the full file is never held in
        memory. A new `@PG` line recording this call is appended to the header.

        Args:
            file: Binary output stream (file-like object)
            compress: Whether to compress the output
            level: Compression level (default: 3)
        """
        write_lines(file, self._lines(), compress=compress, level=level)

    def _lines(self) -> Iterator[str]:
        yield from header_and_bin_lines(self.binset.program_lines, self.binset.bins)

        for contig_id, contig in self.binset.contigs.items():
            sequence = (
                contig.sequence
                if self.sequences is None
                else self.sequences.read(contig_id)
            )
            yield format_contig(contig_id, contig, sequence)

        for contig_id, contig in self.binset.contigs.items():
            for annotation in self._annotations(contig_id, contig) or []:
                yield format_annotation(contig_id, annotation)

    def _annotations(self, contig_id: str, contig: Contig) -> list[Annotation] | None:
        """Return the contig's annotations, read from the store if one is given."""
        if self.annotations is None:
            return contig.annotations
        return self.annotations.read_annotations(contig_id)

    def export_fasta(
        self,
        outdir: Path,
        compress: bool,
        preserve_headers: bool = False,
        group_fasta: bool = False,
        threads: int | None = None,
    ):
        """
        Export FASTA files for each bin in the BinSet.

        Bins are written in parallel. Compression releases the GIL, so threads
        give a real speedup.

        Args:
            outdir: Directory to save FASTA files
            compress: Whether to compress the output
            preserve_headers: Whether to preserve FASTA headers
            group_fasta: Whether to write each bin into a group subdirectory
            threads: Number of worker threads (default: number of CPUs)
        """
        if self.binset.bins is None:
            logger.error("No bins to export.")
            raise click.ClickException("No bins to export.")

        if self.sequences is None and any(
            contig.sequence is None for contig in self.binset.contigs.values()
        ):
            raise click.ClickException(
                "Cannot export FASTA: sequences were not loaded."
            )

        def export_bin(bin):
            logger.info(f"Exporting FASTA for bin {bin.id}.")
            export_path = outdir
            if group_fasta:
                export_path = outdir / bin.group
                export_path.mkdir(parents=True, exist_ok=True)

            bin.export_fasta(
                self.binset.contigs,
                export_path,
                preserve_headers,
                compress,
                sequences=self.sequences,
            )

        with ThreadPoolExecutor(max_workers=threads) as executor:
            # list() forces evaluation so any worker exception is re-raised here
            list(executor.map(export_bin, self.binset.bins))

    def export_gff(self, outdir: Path, group_gff: bool):
        """
        Export GFF files for each bin in the BinSet.

        Args:
            outdir: Directory to save FASTA files
        """
        if self.binset.bins is None:
            logger.error("No bins to export.")
            raise click.ClickException("No bins to export.")
        for bin in self.binset.bins:
            logger.info(f"Exporting GFF for bin {bin.id}.")
            export_path = outdir
            if group_gff:
                export_path = outdir / bin.group
                if not export_path.exists():
                    export_path.mkdir(parents=True, exist_ok=True)

            bin.export_gff(
                self.binset.contigs,
                export_path,
                annotations=self.annotations,
            )

    def summarise_contigs(
        self,
    ) -> Iterator[dict[str, str | int | float | None]]:
        """
        Summarise the contigs in the binset, one dictionary per contig.

        The tRNA and rRNA columns are computed from each contig's annotations, which
        are read from the annotation store when one is given.
        """
        for contig_id, contig in self.binset.contigs.items():
            annotated = contig.model_copy(
                update={"annotations": self._annotations(contig_id, contig)}
            )
            contig_dict = annotated.model_dump(exclude={"annotations", "sequence"})
            contig_dict.update({"trnas": ",".join(contig_dict["trnas"])})
            yield contig_dict

    def write_contig_summary_tsv(self, output_path: Path) -> None:
        """
        Write a TSV file from the summarised contigs.

        Args:
            output_path: Path to write the TSV file to.
        """
        rows = self.summarise_contigs()
        first = next(rows, None)
        if first is None:
            logger.warning("No contigs to write.")
            return

        with atomic_path(output_path) as tmp, open(tmp, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(first.keys()), delimiter="\t")
            writer.writeheader()
            writer.writerow(first)
            writer.writerows(rows)


def export_contig2bin(
    bins: list[Bin] | None,
    path: Path,
    group: str | None,
):
    """
    Export a contig-to-bin mapping file in DAS_Tool format.

    Args:
        bins: The bins to export, or None if the file has no bins
        path: Path to save the contig-to-bin mapping
        group: Only write bins from this group, or all bins if None
    """
    if bins is None:
        logger.error("No bins to export.")
        raise click.ClickException("No bins to export.")

    with atomic_path(path) as tmp, open(tmp, "w") as f:
        for bin in bins:
            if group is None or group == bin.group:
                contigs = bin.contigs
                f.writelines(f"{contig}\t{bin.id}\n" for contig in contigs)


def summarise_bins(
    bins: list[Bin] | None,
    include_statistics: bool = True,
    include_taxonomy: bool = True,
) -> list[dict[str, str | int | float | None]]:
    """
    Flatten bins into a list of dictionaries.

    Args:
        bins: The bins to summarise, or None if the file has no bins
        include_statistics: Whether to include statistics in the output.
        include_taxonomy: Whether to include taxonomy in the output.

    Returns:
        A dictionary summarising the bins
    """
    out_list = []
    if bins is None:
        return out_list
    for bin in bins:
        bin_dict = bin.model_dump(exclude={"statistics", "taxonomy", "contigs"})

        if include_statistics:
            if bin.statistics is not None:
                bin_dict.update(bin.statistics.model_dump(exclude_none=False))
            else:
                logger.warning(f"Bin {bin.id} has no statistics.")
        if include_taxonomy:
            if bin.taxonomy is not None:
                bin_dict.update(bin.taxonomy.model_dump(exclude_none=False))
            else:
                logger.debug(f"Bin {bin.id} has no taxonomy.")

        out_list.append(bin_dict)

    return out_list


def write_bin_summary_tsv(
    bins: list[Bin] | None,
    output_path: Path,
    include_statistics: bool = True,
    include_taxonomy: bool = True,
) -> None:
    """
    Write a TSV file from the summarised bins.

    Args:
        bins: The bins to write, or None if the file has no bins
        output_path: Path to write the TSV file to.
        include_statistics: Whether to include statistics in the output.
        include_taxonomy: Whether to include taxonomy in the output.
    """

    summarised = summarise_bins(
        bins,
        include_statistics=include_statistics,
        include_taxonomy=include_taxonomy,
    )

    if not summarised:
        logger.warning("No bins to write.")
        return

    # Collect all unique fieldnames from all bins
    all_fieldnames = []
    seen = set()
    for row in summarised:
        for key in row:
            if row[key] is None:
                row[key] = ""
            if key not in seen:
                all_fieldnames.append(key)
                seen.add(key)

    with atomic_path(output_path) as tmp, open(tmp, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=all_fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(summarised)

    logger.info(f"Wrote summary to {output_path}")


def write_group_summary_tsv(
    bins: list[Bin] | None,
    output_path: Path,
) -> None:
    """
    Write a TSV file summarising bins at the group level.

    Args:
        bins: The bins to summarise, or None if the file has no bins
        output_path: Path to write the TSV file to.
    """
    summaries = summarise_bins(bins, include_statistics=True, include_taxonomy=False)
    out_dict = {}

    for summary in summaries:
        group = summary["group"]
        mimag = summary.get("mimag")

        if out_dict.get(group) is None:
            out_dict[group] = {
                "total": 0,
                "high": 0,
                "medium": 0,
                "low": 0,
                "unknown": 0,
            }

        out_dict[group]["total"] += 1

        mimag_key = str(mimag) if mimag is not None else "unknown"
        if mimag_key in out_dict[group]:
            out_dict[group][mimag_key] += 1

    # Write to TSV
    fieldnames = ["group", "total", "high", "medium", "low", "unknown"]
    with atomic_path(output_path) as tmp, open(tmp, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for group, counts in out_dict.items():
            row = {"group": group, **counts}
            writer.writerow(row)

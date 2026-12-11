import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import IO

import click
import zstandard as zstd
from loguru import logger
from pydantic import TypeAdapter

from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.bin import Bin
from metabintools.dataclasses.contig import Contig
from metabintools.dataclasses.sequence_store import SequenceStore

_STR_ADAPTER = TypeAdapter(str)
_CONTIG_ADAPTER = TypeAdapter(Contig)
_BIN_ADAPTER = TypeAdapter(Bin)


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
        Write the BinSet to a binary stream, optionally compressing it with zstd.

        The JSON is streamed one contig or bin at a time, so the full document is
        never held in memory.

        Args:
            file: Binary output stream (file-like object)
            compress: Whether to compress the output
            level: Compression level (default: 3)
        """
        if compress:
            cctx = zstd.ZstdCompressor(level=level)
            with cctx.stream_writer(file, closefd=False) as writer:
                self._write_json(writer)
        else:
            self._write_json(file)

        file.flush()

    def _write_json(self, out: IO):
        out.write(b'{"contigs":{')
        for i, (contig_id, contig) in enumerate(self.binset.contigs.items()):
            if i:
                out.write(b",")
            out.write(_STR_ADAPTER.dump_json(contig_id))
            out.write(b":")
            contig = self._with_stored_data(contig_id, contig)
            out.write(_CONTIG_ADAPTER.dump_json(contig))
        out.write(b'},"bins":')

        if self.binset.bins is None:
            out.write(b"null")
        else:
            out.write(b"[")
            for i, bin in enumerate(self.binset.bins):
                if i:
                    out.write(b",")
                out.write(_BIN_ADAPTER.dump_json(bin))
            out.write(b"]")
        out.write(b"}")

    def _with_stored_data(self, contig_id: str, contig: Contig) -> Contig:
        """Return the contig with its sequence and annotations read from the stores."""
        update = {}
        if self.sequences is not None:
            update["sequence"] = self.sequences.read(contig_id)
        if self.annotations is not None:
            update["annotations"] = self.annotations.read_annotations(contig_id)
        return contig.model_copy(update=update) if update else contig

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

    def export_contig2bin(self, path: Path, group: str | None):
        """
        Export a contig-to-bin mapping file in DAS_Tool format.

        Args:
            path: Path to save the contig-to-bin mapping
        """
        if self.binset.bins is None:
            logger.error("No bins to export.")
            raise click.ClickException("No bins to export.")

        with open(path, "w") as f:
            for bin in self.binset.bins:
                if group is None or group == bin.group:
                    contigs = bin.contigs
                    f.writelines(f"{contig}\t{bin.id}\n" for contig in contigs)

    def summarise_bins(
        self,
        include_statistics: bool = True,
        include_taxonomy: bool = True,
    ) -> list[dict[str, str | int | float | None]]:
        """
        Flatten the bins in the BinSet into a list of dictionaries.

        Args:
            include_statistics: Whether to include statistics in the output.
            include_taxonomy: Whether to include taxonomy in the output.

        Returns:
            A dictionary summarising the bins
        """
        out_list = []
        if self.binset.bins is None:
            return out_list
        for bin in self.binset.bins:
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

    def summarise_contigs(
        self,
    ) -> list[dict[str, str | int | float | None]]:
        """
        Summarise the contigs in the binset.

        Returns:
            A list of dictionaries, each representing a contig.
        """
        out_list = []
        for contig in self.binset.contigs.values():
            contig_dict = contig.model_dump(exclude={"annotations", "sequence"})
            contig_dict.update({"trnas": ",".join(contig_dict["trnas"])})
            out_list.append(contig_dict)
        return out_list

    def write_contig_summary_tsv(self, output_path: Path) -> None:
        """
        Write a TSV file from the summarised contigs.

        Args:
            output_path: Path to write the TSV file to.
        """
        summarised = self.summarise_contigs()
        if not summarised:
            logger.warning("No contigs to write.")
            return

        with open(output_path, "w", newline="") as f:
            writer = csv.DictWriter(
                f, fieldnames=list(summarised[0].keys()), delimiter="\t"
            )
            writer.writeheader()
            writer.writerows(summarised)

    def write_bin_summary_tsv(
        self,
        output_path: Path,
        include_statistics: bool = True,
        include_taxonomy: bool = True,
    ) -> None:
        """
        Write a TSV file from the summarised bins.

        Args:
            output_path: Path to write the TSV file to.
            include_statistics: Whether to include statistics in the output.
            include_taxonomy: Whether to include taxonomy in the output.
        """

        summarised = self.summarise_bins(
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

        with open(output_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=all_fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerows(summarised)

        logger.info(f"Wrote summary to {output_path}")

    def write_group_summary_tsv(
        self,
        output_path: Path,
    ) -> None:
        """
        Write a TSV file summarising bins at the group level.

        Args:
            output_path: Path to write the TSV file to.
        """
        summaries = self.summarise_bins(include_statistics=True, include_taxonomy=False)
        out_dict = {}

        for summary in summaries:
            group = summary["group"]
            mimag = summary["mimag"]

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
        with open(output_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            for group, counts in out_dict.items():
                row = {"group": group, **counts}
                writer.writerow(row)

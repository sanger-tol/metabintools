import gzip
from functools import partial
from pathlib import Path

from loguru import logger
from pydantic import BaseModel, Field

from metabintools.bin_utils import atomic_path
from metabintools.binstatistics import CalculateBinStatistics
from metabintools.dataclasses.annotation import Annotation
from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.bin_statistics import BinStatistics
from metabintools.dataclasses.bin_taxonomy import BinTaxonomy
from metabintools.dataclasses.contig import Contig
from metabintools.dataclasses.sequence_store import SequenceStore

GZIP_COMPRESSLEVEL = 6


class Bin(BaseModel):
    id: str = Field(..., description="Name of the bin.")
    import_name: str = Field(
        ..., frozen=True, description="File the bin was imported from."
    )
    group: str = Field(..., description="Group the bin belongs to, e.g. a binner.")
    contigs: list[str] = Field(..., description="List of contig IDs in the bin.")
    statistics: BinStatistics | None = Field(
        None, description="Statistics for the bin."
    )
    taxonomy: BinTaxonomy | None = Field(None, description="Taxonomy for the bin.")

    def update_statistics(
        self,
        contig_dict: dict[str, Contig],
        annotations: AnnotationStore | None = None,
    ) -> "Bin":
        """
        Updates all bin statistics.

        Args:
            contig_dict: Dictionary mapping contig IDs to `Contig` instances.
            annotations: Store to read annotations from. The tRNA and rRNA statistics
                depend on them. If None, each contig's `annotations` is used.

        Returns:
            The updated `Bin` instance with populated statistics.
        """
        bin_contigs = {cid: contig_dict[cid] for cid in self.contigs}
        if annotations is not None:
            bin_contigs = {
                cid: contig.model_copy(
                    update={"annotations": annotations.read_annotations(cid)}
                )
                for cid, contig in bin_contigs.items()
            }

        statistics = (
            self.statistics.model_copy() if self.statistics else BinStatistics()
        )

        statistics.length = CalculateBinStatistics.bin_size(bin_contigs)
        statistics.longest = CalculateBinStatistics.bin_longest_contig(bin_contigs)
        statistics.n_contigs = len(bin_contigs)
        statistics.n_circular = CalculateBinStatistics.bin_n_circular(bin_contigs)
        statistics.n50 = CalculateBinStatistics.bin_n50(bin_contigs)
        statistics.coverage = CalculateBinStatistics.bin_coverage(bin_contigs)
        statistics.n_unique_trnas = CalculateBinStatistics.bin_n_unique_trnas(
            bin_contigs
        )
        statistics.has_5s = CalculateBinStatistics.bin_has_5s(bin_contigs)
        statistics.has_16s = CalculateBinStatistics.bin_has_16s(bin_contigs)
        statistics.has_23s = CalculateBinStatistics.bin_has_23s(bin_contigs)
        statistics.update_mimag()

        return self.model_copy(update={"statistics": statistics})

    def export_fasta(
        self,
        contig_dict: dict[str, Contig],
        output_dir: Path,
        preserve_headers: bool = False,
        compress: bool = True,
        sequences: SequenceStore | None = None,
    ) -> None:
        """
        Writes the bin as a FASTA file.

        Args:
            contig_dict: Dictionary of contigs.
            output_dir: Path to the directory to write FASTA files.
            preserve_headers: Whether to preserve the contig headers in the output.
            compress: Whether to compress the output file using gzip.
            sequences: Store to read sequences from. If None, each contig's
                `sequence` is used.
        """
        bin_contigs = {cid: contig_dict[cid] for cid in self.contigs}

        outfile = output_dir / (f"{self.id}.fa" + (".gz" if compress else ""))
        open_func = (
            partial(gzip.open, compresslevel=GZIP_COMPRESSLEVEL) if compress else open
        )

        with atomic_path(outfile) as tmp, open_func(tmp, "wt") as f:
            for contig_id, contig in bin_contigs.items():
                logger.debug(f"Writing contig {contig.id}")
                header = contig.header if preserve_headers else contig.id
                sequence = (
                    contig.sequence if sequences is None else sequences.read(contig_id)
                )
                f.write(f">{header}\n{sequence}\n")

    def export_gff(
        self,
        contig_dict: dict[str, Contig],
        output_dir: Path,
        annotations: AnnotationStore | None = None,
    ) -> None:
        """
        Writes the bin annotations to a GFF file.

        Args:
            contig_dict: Dictionary of contigs.
            output_dir: Path to the directory to write GFF files.
            annotations: Store to read annotations from. If None, each contig's
                `annotations` is used.
        """

        def contig_annotations(cid: str) -> list[Annotation]:
            if annotations is None:
                return contig_dict[cid].annotations or []
            return annotations.read_annotations(cid) or []

        if not any(contig_annotations(cid) for cid in self.contigs):
            logger.warning(f"No annotations found for bin {self.id}, skipping.")
            return

        outfile = output_dir / f"{self.id}.gff"

        with atomic_path(outfile) as tmp, open(tmp, "wt") as f:
            f.write("##gff-version 3\n")
            for cid in self.contigs:
                f.writelines(
                    annotation.to_gff_record() + "\n"
                    for annotation in contig_annotations(cid)
                )

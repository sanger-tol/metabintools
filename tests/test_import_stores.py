"""Tests that the store-backed import path matches the in-memory import path."""

import io
from contextlib import ExitStack
from pathlib import Path

import pytest

from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.bin import Bin
from metabintools.dataclasses.binset import BinSet
from metabintools.dataclasses.sequence_store import SequenceStore
from metabintools.enums import Assembler
from metabintools.export.binset_exporter import BinSetExporter
from metabintools.import_data.annotation import ContigAnnotator
from metabintools.import_data.assembly import parse_assembly_fasta

TEST_DATA_DIR = Path(__file__).parent / "data"
ASSEMBLY = TEST_DATA_DIR / "asm.fasta"
ASSEMBLY_GFF = TEST_DATA_DIR / "asm.gff"

GFF_LINES_A = [
    "##gff-version 3",
    "# a comment",
    "",
    "contig1\t.\ttRNA\t1\t3\t.\t+\t.\tID=tRNA_1;isotype=tRNA-Ala",
    "contig1\tProdigal\tCDS\t5\t9\t10.5\t-\t0\tID=cds_1;product=hypothetical protein",
    "this line is malformed",
    "contig2\t.\trRNA\t2\t6\t.\t+\t.\tID=rRNA_16S;product=16S ribosomal RNA",
    "contig9\t.\ttRNA\t1\t2\t.\t+\t.\tID=tRNA_x;isotype=tRNA-Met",
    "contig2\t.\tbad\tx\t6\t.\t+\t.\tID=bad_start",
]
GFF_LINES_B = [
    "contig1\t.\ttRNA\t2\t4\t.\t-\t.\tID=tRNA_2;isotype=tRNA-Arg",
    "contig2\t.\ttRNA\t1\t3\t.\t+\t.\tID=tRNA_3;isotype=tRNA-Gly",
    "contig3\t.\trRNA\t1\t5\t.\t+\t.\tID=rRNA_5S;product=5S ribosomal RNA",
]


def write_gff(path: Path, lines: list[str], newline: str) -> Path:
    path.write_bytes(newline.join(lines).encode("utf-8") + newline.encode("utf-8"))
    return path


def load_assembly() -> dict:
    return parse_assembly_fasta(ASSEMBLY, Assembler.metamdbg)


def annotations_of(contigs: dict) -> dict:
    return {cid: contig.annotations for cid, contig in contigs.items()}


def store_annotations(store: AnnotationStore, contig_ids) -> dict:
    return {cid: store.read_annotations(cid) for cid in contig_ids}


@pytest.fixture
def annotated_binset():
    """A BINS set with annotations and statistics, built in memory."""
    contigs = load_assembly()
    contigs = ContigAnnotator().annotate_contigs(contigs, ASSEMBLY_GFF)
    binset = BinSet(
        contigs=contigs,
        bins=[
            Bin(
                id="bin1",
                import_name="bin1.fa",
                group="test",
                contigs=["contig1", "contig2"],
            ),
            Bin(
                id="bin2",
                import_name="bin2.fa",
                group="test",
                contigs=["contig3"],
            ),
        ],
    )
    return binset.update_statistics()


class TestStatisticsHydration:
    def test_store_statistics_match_in_memory(self, annotated_binset):
        assert annotated_binset.bins[0].statistics.n_unique_trnas > 0
        assert annotated_binset.bins[0].statistics.has_16s

        payload = io.BytesIO()
        BinSetExporter(annotated_binset).write_binsfile(payload)

        with ExitStack() as stack:
            sequences = stack.enter_context(SequenceStore())
            annotations = stack.enter_context(AnnotationStore())
            light = BinSet.read_binsfile(
                io.BytesIO(payload.getvalue()),
                include_sequences=False,
                sequence_store=sequences,
                annotation_store=annotations,
            )
            assert all(c.annotations is None for c in light.contigs.values())

            hydrated = light.update_statistics(annotations=annotations)

        assert [b.statistics for b in hydrated.bins] == [
            b.statistics for b in annotated_binset.bins
        ]


class TestAnnotationStore:
    @pytest.mark.parametrize("newline", ["\n", "\r\n", "\r"])
    def test_annotate_store_matches_in_memory(self, tmp_path, newline):
        gff = write_gff(tmp_path / "a.gff", GFF_LINES_A, newline)
        contigs = load_assembly()

        expected = annotations_of(ContigAnnotator().annotate_contigs(contigs, gff))
        with AnnotationStore() as target:
            ContigAnnotator().annotate_store(
                contigs.keys(), gff, False, lambda cid: None, target
            )
            actual = store_annotations(target, contigs.keys())

        assert actual == expected
        assert expected["contig1"] is not None
        assert expected["contig3"] is None

    def test_annotate_store_overwrite_matches_in_memory(self, tmp_path):
        gff_a = write_gff(tmp_path / "a.gff", GFF_LINES_A, "\n")
        gff_b = write_gff(tmp_path / "b.gff", GFF_LINES_B, "\n")
        contigs = load_assembly()
        base = ContigAnnotator().annotate_contigs(contigs, gff_a)

        for overwrite in (False, True):
            expected = annotations_of(
                ContigAnnotator().annotate_contigs(base, gff_b, overwrite=overwrite)
            )
            with AnnotationStore() as previous, AnnotationStore() as target:
                for cid in contigs:
                    previous.add_annotations(cid, base[cid].annotations)
                ContigAnnotator().annotate_store(
                    contigs.keys(), gff_b, overwrite, previous.read_annotations, target
                )
                actual = store_annotations(target, contigs.keys())
            assert actual == expected

    def test_chained_gffs_match_in_memory(self, tmp_path):
        gff_a = write_gff(tmp_path / "a.gff", GFF_LINES_A, "\r\n")
        gff_b = write_gff(tmp_path / "b.gff", GFF_LINES_B, "\r")
        contigs = load_assembly()

        expected = annotations_of(
            ContigAnnotator().annotate_contigs(
                ContigAnnotator().annotate_contigs(contigs, gff_a), gff_b
            )
        )

        binset = BinSet(contigs=contigs, bins=None)
        with AnnotationStore() as first, AnnotationStore() as second:
            step1 = binset.add_contig_annotations(gff_a, target=first)
            step2 = step1.add_contig_annotations(
                gff_b, annotations=first, target=second
            )
            actual = store_annotations(second, step2.contigs.keys())

        assert actual == expected
        assert expected["contig1"] and len(expected["contig1"]) > 2

    def test_add_contig_annotations_store_matches_in_memory(self, tmp_path):
        gff = write_gff(tmp_path / "a.gff", GFF_LINES_A, "\n")
        binset = BinSet(contigs=load_assembly(), bins=None)

        expected = binset.add_contig_annotations(gff)
        with AnnotationStore() as target:
            actual_set = binset.add_contig_annotations(gff, target=target)
            actual = store_annotations(target, actual_set.contigs.keys())

        assert actual == annotations_of(expected.contigs)
        assert list(actual_set.contigs) == list(expected.contigs)


class TestAssemblyStore:
    def test_store_matches_in_memory_without_sequence(self):
        plain = load_assembly()

        with SequenceStore() as sequences:
            stored = parse_assembly_fasta(
                ASSEMBLY, Assembler.metamdbg, sequences=sequences
            )

            assert list(stored) == list(plain)
            for cid, contig in stored.items():
                assert contig.sequence is None
                assert sequences.read(cid) == plain[cid].sequence
                assert contig.model_dump(exclude={"sequence"}) == plain[cid].model_dump(
                    exclude={"sequence"}
                )

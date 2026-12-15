"""Tests for streaming BINS file reads and sequence-less reads."""

import csv
import io
from contextlib import ExitStack
from itertools import chain
from pathlib import Path

import click
import pytest

from metabintools.bins_format import BinsFormatError
from metabintools.dataclasses.annotation import Annotation
from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.binset import BinSet, BinsStream
from metabintools.dataclasses.contig import Contig
from metabintools.dataclasses.sequence_store import SequenceStore
from metabintools.enums import Frame, Strand
from metabintools.export.binset_exporter import (
    BinSetExporter,
    header_and_bin_lines,
    write_lines,
)
from metabintools.operations.merge import MergeInput, merge_binsets

TEST_DATA_DIR = Path(__file__).parent / "data"
PLAIN_BINS = TEST_DATA_DIR / "test_binset.bins"
ZSTD_BINS = TEST_DATA_DIR / "test_binset.bins.zstd"


def read_full(path: Path) -> BinSet:
    with open(path, "rb") as f:
        return BinSet.read_binsfile(f)


def _payload(*lines: str) -> bytes:
    """Build a BINS 1.0 file from data lines, after the @HD header."""
    return "".join(f"{line}\n" for line in ["@HD\tVN:1.0", *lines]).encode()


def _without_program_lines(binset: BinSet) -> BinSet:
    return binset.model_copy(update={"program_lines": []})


def _contig(contig_id: str) -> str:
    return (
        f"CONTIG\tid={contig_id}\theader={contig_id}\tsequence_length=4\tsequence=ACGT"
    )


def _annot(contig_id: str) -> str:
    return (
        f"ANNOT\tcontig={contig_id}\tseqname={contig_id}\tsource=test\tfeature=CDS"
        "\tstart=1\tend=10\tstrand=+\tframe=0"
    )


_BIN = 'BIN\tid=b1\timport_name=b1.fa\tgroup=g\tcontigs=["c1"]'


class TestReadBinsfile:
    def test_plain_contents(self):
        binset = read_full(PLAIN_BINS)
        assert list(binset.contigs) == ["contig1", "contig2"]
        assert binset.contigs["contig1"].sequence == "ACGTACGTACGT"
        assert binset.contigs["contig1"].topology == "circular"
        assert binset.contigs["contig1"].gc == 0.5
        assert [bin.id for bin in binset.bins] == ["bin1", "bin2"]
        assert binset.bins[0].contigs == ["contig1"]
        assert binset.bins[0].statistics.n50 == 12
        assert binset.bins[0].taxonomy.tax_phylum == "Bacillota"

    def test_zstd_matches_plain(self):
        assert read_full(ZSTD_BINS) == read_full(PLAIN_BINS)

    def test_bytesio_without_peek(self):
        binset = BinSet.read_binsfile(io.BytesIO(PLAIN_BINS.read_bytes()))
        assert binset == read_full(PLAIN_BINS)

    def test_bytesio_zstd(self):
        binset = BinSet.read_binsfile(io.BytesIO(ZSTD_BINS.read_bytes()))
        assert binset == read_full(PLAIN_BINS)

    def test_sequences_kept_by_default(self):
        binset = read_full(PLAIN_BINS)
        assert all(c.sequence for c in binset.contigs.values())

    def test_include_sequences_false_drops_sequences(self):
        with open(PLAIN_BINS, "rb") as f:
            light = BinSet.read_binsfile(f, include_sequences=False)
        full = read_full(PLAIN_BINS)

        assert light.contigs.keys() == full.contigs.keys()
        for cid, contig in light.contigs.items():
            assert contig.sequence is None
            assert contig.gc == full.contigs[cid].gc
            assert contig.sequence_length == full.contigs[cid].sequence_length
        assert light.bins == full.bins

    def test_missing_sequence_raises_when_sequences_required(self):
        payload = _payload("CONTIG\tid=c1\theader=c1\tsequence_length=4")
        with pytest.raises(ValueError, match="c1"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_empty_sequence_raises_when_sequences_required(self):
        payload = _payload("CONTIG\tid=c1\theader=c1\tsequence_length=4\tsequence=")
        with pytest.raises(BinsFormatError, match="Line 2"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_missing_sequence_allowed_when_sequences_not_required(self):
        payload = _payload("CONTIG\tid=c1\theader=c1\tsequence_length=4\tgc=0.5")
        binset = BinSet.read_binsfile(io.BytesIO(payload), include_sequences=False)
        assert binset.contigs["c1"].sequence is None
        assert binset.contigs["c1"].gc == 0.5
        assert binset.bins is None


class TestWriteReadRoundTrip:
    @pytest.mark.parametrize("compress", [False, True])
    def test_round_trip(self, compress):
        original = read_full(PLAIN_BINS)
        buffer = io.BytesIO()
        BinSetExporter(original).write_binsfile(buffer, compress=compress)
        buffer.seek(0)

        assert _without_program_lines(BinSet.read_binsfile(buffer)) == (
            _without_program_lines(original)
        )

    def test_write_appends_program_line(self):
        original = read_full(PLAIN_BINS)
        buffer = io.BytesIO()
        BinSetExporter(original).write_binsfile(buffer)
        buffer.seek(0)

        written = BinSet.read_binsfile(buffer).program_lines
        assert written[:-1] == original.program_lines
        assert written[-1].startswith("@PG\tID:metabintools-2\t")
        assert "\tPP:metabintools-1\t" in written[-1]


class TestExportFastaGuard:
    def test_export_fasta_rejects_sequence_less_binset(self, tmp_path):
        with open(PLAIN_BINS, "rb") as f:
            light = BinSet.read_binsfile(f, include_sequences=False)

        with pytest.raises(click.ClickException, match="not loaded"):
            BinSetExporter(light).export_fasta(outdir=tmp_path, compress=False)

    def test_export_fasta_works_with_full_binset(self, tmp_path):
        BinSetExporter(read_full(PLAIN_BINS)).export_fasta(
            outdir=tmp_path, compress=False
        )
        assert list(tmp_path.glob("*.fa"))


class TestSequenceStore:
    def test_store_sequences_match_full_read(self):
        full = read_full(PLAIN_BINS)
        with SequenceStore() as store, open(PLAIN_BINS, "rb") as f:
            light = BinSet.read_binsfile(
                f, include_sequences=False, sequence_store=store
            )

            assert light.contigs.keys() == full.contigs.keys()
            assert light.bins == full.bins
            for cid, contig in full.contigs.items():
                assert light.contigs[cid].sequence is None
                assert store.read(cid) == contig.sequence

    def test_store_requires_include_sequences_false(self):
        with (
            SequenceStore() as store,
            open(PLAIN_BINS, "rb") as f,
            pytest.raises(ValueError, match="include_sequences"),
        ):
            BinSet.read_binsfile(f, sequence_store=store)

    def test_store_missing_sequence_raises(self):
        payload = _payload("CONTIG\tid=c1\theader=c1\tsequence_length=4")
        with SequenceStore() as store, pytest.raises(ValueError, match="c1"):
            BinSet.read_binsfile(
                io.BytesIO(payload), include_sequences=False, sequence_store=store
            )

    def test_store_rejects_lowercase_sequence(self):
        payload = _payload("CONTIG\tid=c1\theader=c1\tsequence_length=4\tsequence=acgt")
        with SequenceStore() as store, pytest.raises(ValueError, match="c1"):
            BinSet.read_binsfile(
                io.BytesIO(payload), include_sequences=False, sequence_store=store
            )

    def test_fasta_export_via_store_matches_in_memory(self, tmp_path):
        expected_dir = tmp_path / "expected"
        actual_dir = tmp_path / "actual"
        expected_dir.mkdir()
        actual_dir.mkdir()

        BinSetExporter(read_full(PLAIN_BINS)).export_fasta(
            outdir=expected_dir, compress=False, threads=2
        )
        with SequenceStore() as store, open(PLAIN_BINS, "rb") as f:
            light = BinSet.read_binsfile(
                f,
                include_sequences=False,
                include_annotations=False,
                sequence_store=store,
            )
            BinSetExporter(light, sequences=store).export_fasta(
                outdir=actual_dir, compress=False, threads=2
            )

        expected = sorted(expected_dir.glob("*.fa"))
        assert expected
        assert sorted(p.name for p in actual_dir.glob("*.fa")) == [
            p.name for p in expected
        ]
        for path in expected:
            assert (actual_dir / path.name).read_text() == path.read_text()


class TestIncludeAnnotations:
    @staticmethod
    def _annotated_payload() -> tuple[bytes, str]:
        binset = read_full(PLAIN_BINS)
        first = next(iter(binset.contigs))
        annotations = [
            Annotation(
                seqname=first,
                source="test",
                feature="tRNA",
                start=1,
                end=10,
                score=None,
                strand=Strand.FORWARD,
                frame=Frame.UNSPECIFIED,
                attributes={"isotype": "Ala", "note": ["a", {"b": [1, 2]}]},
            ),
            Annotation(
                seqname=first,
                source="test",
                feature="rRNA",
                start=20,
                end=30,
                score=1.5,
                strand=Strand.REVERSE,
                frame=Frame.ZERO,
                attributes={"product": "16S"},
            ),
        ]
        contig = binset.contigs[first].model_copy(update={"annotations": annotations})
        annotated = binset.model_copy(
            update={"contigs": {**binset.contigs, first: contig}}
        )
        buffer = io.BytesIO()
        BinSetExporter(annotated).write_binsfile(buffer)
        return buffer.getvalue(), first

    def test_annotations_kept_by_default(self):
        payload, first = self._annotated_payload()
        binset = BinSet.read_binsfile(io.BytesIO(payload))
        assert [a.attributes for a in binset.contigs[first].annotations] == [
            {"isotype": "Ala", "note": ["a", {"b": [1, 2]}]},
            {"product": "16S"},
        ]

    def test_annotations_skipped_when_not_requested(self):
        payload, first = self._annotated_payload()
        full = BinSet.read_binsfile(io.BytesIO(payload))
        light = BinSet.read_binsfile(io.BytesIO(payload), include_annotations=False)

        assert light.bins == full.bins
        assert light.contigs.keys() == full.contigs.keys()
        for cid, contig in full.contigs.items():
            assert light.contigs[cid] == contig.model_copy(update={"annotations": None})
        assert light.contigs[first].trnas == []
        assert light.contigs[first].has_16s is False


class TestAnnotationStore:
    def test_store_annotations_round_trip(self):
        payload, _ = TestIncludeAnnotations._annotated_payload()
        full = BinSet.read_binsfile(io.BytesIO(payload))
        with AnnotationStore() as store:
            light = BinSet.read_binsfile(io.BytesIO(payload), annotation_store=store)

            assert light.bins == full.bins
            assert light.contigs.keys() == full.contigs.keys()
            for cid, contig in full.contigs.items():
                assert light.contigs[cid].annotations is None
                assert store.read_annotations(cid) == contig.annotations

    def test_gff_export_via_store_matches_in_memory(self, tmp_path):
        payload, _ = TestIncludeAnnotations._annotated_payload()
        expected_dir = tmp_path / "expected"
        actual_dir = tmp_path / "actual"
        expected_dir.mkdir()
        actual_dir.mkdir()

        BinSetExporter(BinSet.read_binsfile(io.BytesIO(payload))).export_gff(
            outdir=expected_dir, group_gff=False
        )
        with AnnotationStore() as store:
            light = BinSet.read_binsfile(
                io.BytesIO(payload),
                include_sequences=False,
                annotation_store=store,
            )
            BinSetExporter(light, annotations=store).export_gff(
                outdir=actual_dir, group_gff=False
            )

        expected = sorted(expected_dir.glob("*.gff"))
        assert expected
        assert sorted(p.name for p in actual_dir.glob("*.gff")) == [
            p.name for p in expected
        ]
        for path in expected:
            assert (actual_dir / path.name).read_text() == path.read_text()

    def test_contig_summary_via_store_matches_in_memory(self, tmp_path):
        payload, first = TestIncludeAnnotations._annotated_payload()
        expected_path = tmp_path / "expected.tsv"
        actual_path = tmp_path / "actual.tsv"

        BinSetExporter(
            BinSet.read_binsfile(io.BytesIO(payload))
        ).write_contig_summary_tsv(output_path=expected_path)
        with AnnotationStore() as store:
            light = BinSet.read_binsfile(
                io.BytesIO(payload),
                include_sequences=False,
                annotation_store=store,
            )
            BinSetExporter(light, annotations=store).write_contig_summary_tsv(
                output_path=actual_path
            )

        assert actual_path.read_text() == expected_path.read_text()
        with actual_path.open(newline="") as f:
            rows = {row["id"]: row for row in csv.DictReader(f, delimiter="\t")}
        assert rows[first]["trnas"] == "Ala"
        assert rows[first]["has_16s"] == "True"

    def test_store_requires_include_annotations(self):
        payload, _ = TestIncludeAnnotations._annotated_payload()
        with (
            AnnotationStore() as store,
            pytest.raises(ValueError, match="include_annotations"),
        ):
            BinSet.read_binsfile(
                io.BytesIO(payload), include_annotations=False, annotation_store=store
            )


class TestMergeWithStores:
    """The store-backed merge must write the same bytes as the in-memory merge."""

    @staticmethod
    def _payload(binset: BinSet) -> bytes:
        buffer = io.BytesIO()
        BinSetExporter(binset).write_binsfile(buffer)
        return buffer.getvalue()

    @staticmethod
    def _merge_in_memory(payloads: list[bytes]) -> bytes:
        inputs = [MergeInput(BinSet.read_binsfile(io.BytesIO(p))) for p in payloads]
        buffer = io.BytesIO()
        BinSetExporter(merge_binsets(inputs)).write_binsfile(buffer)
        return buffer.getvalue()

    @staticmethod
    def _merge_via_stores(payloads: list[bytes]) -> bytes:
        with ExitStack() as stack:
            inputs = []
            for payload in payloads:
                sequences = stack.enter_context(SequenceStore())
                annotations = stack.enter_context(AnnotationStore())
                binset = BinSet.read_binsfile(
                    io.BytesIO(payload),
                    include_sequences=False,
                    sequence_store=sequences,
                    annotation_store=annotations,
                )
                inputs.append(MergeInput(binset, sequences, annotations))

            out_sequences = stack.enter_context(SequenceStore())
            out_annotations = stack.enter_context(AnnotationStore())
            merged = merge_binsets(
                inputs,
                out_sequences=out_sequences,
                out_annotations=out_annotations,
            )
            buffer = io.BytesIO()
            BinSetExporter(
                merged, sequences=out_sequences, annotations=out_annotations
            ).write_binsfile(buffer)
            return buffer.getvalue()

    def test_disjoint_bins_match_in_memory(self):
        binset = read_full(PLAIN_BINS)
        payloads = [
            self._payload(binset.model_copy(update={"bins": [binset.bins[0]]})),
            self._payload(binset.model_copy(update={"bins": [binset.bins[1]]})),
        ]

        expected = self._merge_in_memory(payloads)
        assert self._merge_via_stores(payloads) == expected
        assert len(BinSet.read_binsfile(io.BytesIO(expected)).bins) == 2

    def test_annotations_match_in_memory(self):
        plain = read_full(PLAIN_BINS)
        annotated_payload, _ = TestIncludeAnnotations._annotated_payload()
        annotated = BinSet.read_binsfile(io.BytesIO(annotated_payload))
        payloads = [
            self._payload(plain.model_copy(update={"bins": [plain.bins[0]]})),
            self._payload(annotated.model_copy(update={"bins": [annotated.bins[1]]})),
        ]

        expected = self._merge_in_memory(payloads)
        assert self._merge_via_stores(payloads) == expected
        merged = BinSet.read_binsfile(io.BytesIO(expected))
        assert any(c.annotations for c in merged.contigs.values())

    def test_conflicting_sequence_raises(self):
        binset = read_full(PLAIN_BINS)
        cid = next(iter(binset.contigs))
        contig = binset.contigs[cid]
        changed = contig.model_copy(update={"sequence": "T" * contig.sequence_length})
        other = binset.model_copy(
            update={
                "contigs": {**binset.contigs, cid: changed},
                "bins": None,
            }
        )
        payloads = [self._payload(binset), self._payload(other)]

        with pytest.raises(click.ClickException, match=cid):
            self._merge_via_stores(payloads)
        with pytest.raises(click.ClickException, match=cid):
            self._merge_in_memory(payloads)

    def test_missing_output_store_raises(self):
        binset = read_full(PLAIN_BINS)
        with SequenceStore() as store, pytest.raises(ValueError, match="out_sequences"):
            merge_binsets([MergeInput(binset, store)])


class TestBinsFormat:
    def test_json_is_rejected(self):
        with pytest.raises(BinsFormatError, match="BINS 1.0"):
            BinSet.read_binsfile(io.BytesIO(b'{"contigs": {}, "bins": null}'))

    def test_missing_header_is_rejected(self):
        with pytest.raises(BinsFormatError, match="BINS 1.0"):
            BinSet.read_binsfile(io.BytesIO(f"{_contig('c1')}\n".encode()))

    def test_wrong_version_is_rejected(self):
        payload = b"@HD\tVN:2.0\n" + _contig("c1").encode() + b"\n"
        with pytest.raises(BinsFormatError, match="2.0"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_header_after_data_is_rejected(self):
        payload = _payload(_contig("c1"), "@PG\tID:x")
        with pytest.raises(BinsFormatError, match="Header lines must come before"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_bin_after_contig_is_rejected(self):
        payload = _payload(_contig("c1"), _BIN)
        with pytest.raises(BinsFormatError, match="BIN lines must come before"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_contig_after_annotation_is_rejected(self):
        payload = _payload(_contig("c1"), _annot("c1"), _contig("c2"))
        with pytest.raises(BinsFormatError, match="CONTIG lines must come before"):
            BinSet.read_binsfile(io.BytesIO(payload))

    @pytest.mark.parametrize(
        "annotations",
        [
            [_annot("c2"), _annot("c1")],
            [_annot("c1"), _annot("c2"), _annot("c1")],
        ],
        ids=["c2-then-c1", "c1-c2-c1"],
    )
    def test_annotations_must_be_grouped_in_contig_order(self, annotations):
        payload = _payload(_contig("c1"), _contig("c2"), *annotations)
        with pytest.raises(BinsFormatError, match="not grouped in CONTIG order"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_annotation_for_unknown_contig_is_rejected(self):
        payload = _payload(_contig("c1"), _annot("c9"))
        with pytest.raises(BinsFormatError, match="unknown contig c9"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_duplicate_contig_is_rejected(self):
        payload = _payload(_contig("c1"), _contig("c1"))
        with pytest.raises(BinsFormatError, match="Duplicate contig c1"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_unknown_record_is_rejected(self):
        payload = _payload("TRNA\tid=c1")
        with pytest.raises(BinsFormatError, match="Unknown line type"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_unknown_keys_are_ignored(self):
        payload = _payload(_contig("c1") + "\tfuture=1")
        binset = BinSet.read_binsfile(io.BytesIO(payload))
        assert binset.contigs["c1"].sequence == "ACGT"

    def test_contig_without_annotations_reads_as_none(self):
        payload = _payload(_contig("c1"), _contig("c2"), _annot("c2"))
        binset = BinSet.read_binsfile(io.BytesIO(payload))
        assert binset.contigs["c1"].annotations is None
        assert len(binset.contigs["c2"].annotations) == 1

    def test_writer_rejects_tab_in_header(self):
        binset = BinSet(
            contigs={
                "c1": Contig(
                    id="c1", header="c1\tx", sequence_length=4, sequence="ACGT"
                )
            }
        )
        with pytest.raises(ValueError, match="tab or line break"):
            BinSetExporter(binset).write_binsfile(io.BytesIO())

    def test_duplicate_program_id_is_rejected(self):
        payload = _payload("@PG\tID:metabintools-1", "@PG\tID:metabintools-1\tCL:x")
        with pytest.raises(BinsFormatError, match="Duplicate @PG ID metabintools-1"):
            BinSet.read_binsfile(io.BytesIO(payload))

    @pytest.mark.parametrize("pp", ["metabintools-2", "metabintools-9"])
    def test_program_pp_must_name_an_earlier_line(self, pp):
        payload = _payload(f"@PG\tID:metabintools-1\tPP:{pp}", "@PG\tID:metabintools-2")
        with pytest.raises(BinsFormatError, match=f"has PP {pp}"):
            BinSet.read_binsfile(io.BytesIO(payload))


class TestMergeProgramLines:
    def test_identical_program_lines_are_kept_once_in_order(self):
        shared = "@PG\tID:metabintools-1\tPN:metabintools\tCL:metabintools import"
        later = "@PG\tID:metabintools-2\tPP:metabintools-1\tCL:metabintools merge"
        contig = Contig(id="c1", header="c1", sequence_length=4, sequence="ACGT")
        first = BinSet(contigs={"c1": contig}, program_lines=[shared])
        second = BinSet(
            contigs={"c2": contig.model_copy(update={"id": "c2"})},
            program_lines=[shared, later],
        )

        merged = merge_binsets([MergeInput(first), MergeInput(second)])
        assert merged.program_lines == [shared, later]

    def test_colliding_ids_are_renumbered_in_timestamp_order(self):
        contig = Contig(id="c1", header="c1", sequence_length=4, sequence="ACGT")
        later = "@PG\tID:metabintools-1\tDT:2026-01-02T00:00:00Z\tCL:later"
        earlier = "@PG\tID:metabintools-1\tDT:2026-01-01T00:00:00Z\tCL:earlier"
        first = BinSet(contigs={"c1": contig}, program_lines=[later])
        second = BinSet(
            contigs={"c2": contig.model_copy(update={"id": "c2"})},
            program_lines=[earlier],
        )

        merged = merge_binsets([MergeInput(first), MergeInput(second)])
        assert merged.program_lines == [
            "@PG\tID:metabintools-1\tDT:2026-01-01T00:00:00Z\tCL:earlier",
            "@PG\tID:metabintools-2\tDT:2026-01-02T00:00:00Z\tCL:later",
        ]


class TestContigOrder:
    def test_longer_contig_after_shorter_is_rejected(self):
        payload = _payload(
            "CONTIG\tid=c1\theader=c1\tsequence_length=4\tsequence=ACGT",
            "CONTIG\tid=c2\theader=c2\tsequence_length=8\tsequence=ACGTACGT",
        )
        with pytest.raises(BinsFormatError, match="contig c2 is longer"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_equal_lengths_are_accepted(self):
        payload = _payload(_contig("c1"), _contig("c2"))
        binset = BinSet.read_binsfile(io.BytesIO(payload))
        assert list(binset.contigs) == ["c1", "c2"]

    def test_zero_bin_lines_read_as_none(self):
        payload = _payload(_contig("c1"))
        assert BinSet.read_binsfile(io.BytesIO(payload)).bins is None
        assert BinsStream(io.BytesIO(payload)).bins is None


class TestBinsStream:
    def test_bins_and_program_lines_match_full_read(self):
        full = read_full(PLAIN_BINS)
        with open(PLAIN_BINS, "rb") as f:
            stream = BinsStream(f)
            assert stream.bins == full.bins
            assert stream.program_lines == full.program_lines

    def test_contig_lines_are_copied_unchanged(self):
        with open(PLAIN_BINS, "rb") as f:
            stream = BinsStream(f)
            lines = list(stream.contig_lines())

        expected = [
            line
            for line in PLAIN_BINS.read_text().splitlines()
            if line.startswith(("CONTIG\t", "ANNOT\t"))
        ]
        assert [line for _, _, line in lines] == expected
        assert [(record, owner) for record, owner, _ in lines] == [
            ("CONTIG", "contig1"),
            ("CONTIG", "contig2"),
        ]

    def test_malformed_contig_after_bins_is_not_parsed_at_construction(self):
        payload = _payload(_BIN, "CONTIG\tbroken")
        stream = BinsStream(io.BytesIO(payload))
        assert [bin.id for bin in stream.bins] == ["b1"]
        with pytest.raises(BinsFormatError, match="Line 3"):
            list(stream.contig_lines())

    def test_bin_after_contig_is_rejected(self):
        stream = BinsStream(io.BytesIO(_payload(_contig("c1"), _BIN)))
        with pytest.raises(BinsFormatError, match="BIN lines must come before"):
            list(stream.contig_lines())

    def test_missing_owner_is_rejected(self):
        stream = BinsStream(io.BytesIO(_payload(_BIN, "CONTIG\theader=c1")))
        with pytest.raises(BinsFormatError, match="missing id"):
            list(stream.contig_lines())

    def test_streamed_copy_round_trips_compressed(self):
        expected = read_full(PLAIN_BINS)
        buffer = io.BytesIO()
        with open(PLAIN_BINS, "rb") as f:
            stream = BinsStream(f)
            lines = chain(
                header_and_bin_lines(stream.program_lines, stream.bins),
                (line for _, _, line in stream.contig_lines()),
            )
            write_lines(buffer, lines, compress=True)
        buffer.seek(0)

        result = BinSet.read_binsfile(buffer)
        assert result.bins == expected.bins
        assert result.contigs == expected.contigs

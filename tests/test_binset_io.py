"""Tests for streaming BINS file reads and sequence-less reads."""

import io
import json
from pathlib import Path

import click
import pytest

from metabintools.dataclasses.annotation import Annotation
from metabintools.dataclasses.annotation_store import AnnotationStore
from metabintools.dataclasses.binset import BinSet
from metabintools.dataclasses.sequence_store import SequenceStore
from metabintools.enums import Frame, Strand
from metabintools.export.binset_exporter import BinSetExporter

TEST_DATA_DIR = Path(__file__).parent / "data"
PLAIN_BINS = TEST_DATA_DIR / "test_binset.bins"
ZSTD_BINS = TEST_DATA_DIR / "test_binset.bins.zstd"


def read_full(path: Path) -> BinSet:
    with open(path, "rb") as f:
        return BinSet.read_binsfile(f)


class TestReadBinsfile:
    def test_plain_matches_full_json_parse(self):
        raw = PLAIN_BINS.read_bytes()
        expected = BinSet.model_validate_json(raw)
        assert read_full(PLAIN_BINS) == expected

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
        payload = json.dumps(
            {
                "contigs": {
                    "c1": {"id": "c1", "header": "c1", "sequence_length": 4},
                },
                "bins": None,
            }
        ).encode()
        with pytest.raises(ValueError, match="c1"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_null_sequence_raises_when_sequences_required(self):
        payload = json.dumps(
            {
                "contigs": {
                    "c1": {
                        "id": "c1",
                        "header": "c1",
                        "sequence": None,
                        "sequence_length": 4,
                    },
                },
                "bins": None,
            }
        ).encode()
        with pytest.raises(ValueError, match="c1"):
            BinSet.read_binsfile(io.BytesIO(payload))

    def test_missing_sequence_allowed_when_sequences_not_required(self):
        payload = json.dumps(
            {
                "contigs": {
                    "c1": {
                        "id": "c1",
                        "header": "c1",
                        "sequence_length": 4,
                        "gc": 0.5,
                    },
                },
                "bins": None,
            }
        ).encode()
        binset = BinSet.read_binsfile(io.BytesIO(payload), include_sequences=False)
        assert binset.contigs["c1"].sequence is None
        assert binset.contigs["c1"].gc == 0.5


class TestWriteReadRoundTrip:
    @pytest.mark.parametrize("compress", [False, True])
    def test_round_trip(self, compress):
        original = read_full(PLAIN_BINS)
        buffer = io.BytesIO()
        BinSetExporter(original).write_binsfile(buffer, compress=compress)
        buffer.seek(0)

        assert BinSet.read_binsfile(buffer) == original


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
        payload = json.dumps(
            {
                "contigs": {
                    "c1": {"id": "c1", "header": "c1", "sequence_length": 4},
                },
                "bins": None,
            }
        ).encode()
        with SequenceStore() as store, pytest.raises(ValueError, match="c1"):
            BinSet.read_binsfile(
                io.BytesIO(payload), include_sequences=False, sequence_store=store
            )

    def test_store_rejects_lowercase_sequence(self):
        payload = json.dumps(
            {
                "contigs": {
                    "c1": {
                        "id": "c1",
                        "header": "c1",
                        "sequence": "acgt",
                        "sequence_length": 4,
                    },
                },
                "bins": None,
            }
        ).encode()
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
    def test_store_gff_text_matches_annotations(self):
        payload, _ = TestIncludeAnnotations._annotated_payload()
        full = BinSet.read_binsfile(io.BytesIO(payload))
        with AnnotationStore() as store:
            light = BinSet.read_binsfile(io.BytesIO(payload), annotation_store=store)

            assert light.bins == full.bins
            assert light.contigs.keys() == full.contigs.keys()
            for cid, contig in full.contigs.items():
                assert light.contigs[cid].annotations is None
                expected = "".join(
                    a.to_gff_record() + "\n" for a in contig.annotations or []
                )
                assert store.read(cid) == expected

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

    def test_store_requires_include_annotations(self):
        payload, _ = TestIncludeAnnotations._annotated_payload()
        with (
            AnnotationStore() as store,
            pytest.raises(ValueError, match="include_annotations"),
        ):
            BinSet.read_binsfile(
                io.BytesIO(payload), include_annotations=False, annotation_store=store
            )

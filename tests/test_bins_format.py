"""Unit tests for encoding and decoding BINS 1.0 lines."""

import re
from importlib.metadata import version

import pytest

from metabintools.bins_format import (
    FORMAT_VERSION,
    annotation_from_fields,
    bin_from_fields,
    contig_from_fields,
    format_annotation,
    format_bin,
    format_contig,
    format_header,
    format_program,
    merge_program_lines,
    parse_line,
    parse_tags,
)
from metabintools.dataclasses.annotation import Annotation
from metabintools.dataclasses.bin import Bin
from metabintools.dataclasses.bin_statistics import BinStatistics
from metabintools.dataclasses.bin_taxonomy import BinTaxonomy
from metabintools.dataclasses.contig import Contig
from metabintools.enums import Frame, QualityTool, Strand


def _fields(line: str) -> dict[str, str]:
    _, fields = parse_line(line)
    return fields


def _annotation(**overrides) -> Annotation:
    data = {
        "seqname": "c1",
        "source": "prodigal",
        "feature": "CDS",
        "start": 1,
        "end": 10,
        "score": 1.5,
        "strand": Strand.FORWARD,
        "frame": Frame.ZERO,
        "attributes": {"product": "x=y", "tags": ["a", "b"]},
    }
    data.update(overrides)
    return Annotation(**data)


def _annot_fields(**overrides: str) -> dict[str, str]:
    fields = {
        "contig": "c1",
        "seqname": "c1",
        "source": "s",
        "feature": "CDS",
        "start": "1",
        "end": "10",
        "strand": "+",
        "frame": "0",
    }
    fields.update(overrides)
    return fields


class TestHeader:
    def test_format_header(self):
        assert format_header() == f"@HD\tVN:{FORMAT_VERSION}"
        assert FORMAT_VERSION == "1.0"


class TestRoundTrip:
    def test_bin(self):
        original = Bin(
            id="b1",
            import_name="b1.fa",
            group="metabat",
            contigs=["c1", "c2 with spaces and ünïcode"],
            statistics=BinStatistics(
                length=100, has_5s=True, quality_tool=QualityTool.checkm
            ),
            taxonomy=BinTaxonomy(
                tax_source="gtdbtk",
                tax_classification="d__Bacteria;p__Firmicutes;c__;o__;f__;g__;s__",
                tax_phylum="Firmicutes",
                taxid=1239,
            ),
        )
        assert bin_from_fields(_fields(format_bin(original))) == original

    def test_bin_without_statistics_or_taxonomy(self):
        original = Bin(id="b1", import_name="b1.fa", group="g", contigs=["c1"])
        restored = bin_from_fields(_fields(format_bin(original)))
        assert restored == original
        assert restored.statistics is None
        assert restored.taxonomy is None

    def test_contig(self):
        original = Contig(
            id="c1",
            header="c1 length=4 description=a=b",
            sequence="ACGT",
            sequence_length=4,
            topology="circular",
            coverage=2.5,
            gc=0.5,
        )
        line = format_contig(original.id, original, original.sequence)
        assert contig_from_fields(_fields(line), original.sequence) == original

    def test_annotation(self):
        original = _annotation()
        line = format_annotation("c1", original)
        assert annotation_from_fields(_fields(line)) == original

    def test_annotation_without_score(self):
        original = _annotation(score=None, attributes={})
        line = format_annotation("c1", original)
        assert "score=" not in line
        restored = annotation_from_fields(_fields(line))
        assert restored == original
        assert restored.score is None


class TestWriteRejectsLineBreaks:
    @pytest.mark.parametrize("bad", ["a\tb", "a\nb", "a\rb"])
    def test_bin_scalar_fields(self, bad):
        bin = Bin(id=bad, import_name="b1.fa", group="g", contigs=["c1"])
        with pytest.raises(ValueError, match="tab or line break"):
            format_bin(bin)

    @pytest.mark.parametrize("bad", ["a\tb", "a\nb"])
    def test_bin_contig_list(self, bad):
        bin = Bin(id="b1", import_name="b1.fa", group="g", contigs=[bad])
        with pytest.raises(ValueError, match="tab or line break"):
            format_bin(bin)

    def test_contig_header(self):
        contig = Contig(id="c1", header="c1\tx", sequence_length=4)
        with pytest.raises(ValueError, match="tab or line break"):
            format_contig("c1", contig, None)

    def test_contig_sequence(self):
        contig = Contig(id="c1", header="c1", sequence_length=4)
        with pytest.raises(ValueError, match="tab or line break"):
            format_contig("c1", contig, "AC\nGT")

    @pytest.mark.parametrize(
        "attributes",
        [
            {"product": "a\tb"},
            {"product": "a\nb"},
            {"a\tb": "value"},
            {"outer": {"inner": ["ok", "bad\rvalue"]}},
        ],
    )
    def test_annotation_attributes_including_nested(self, attributes):
        annotation = _annotation(attributes=attributes)
        with pytest.raises(ValueError, match="tab or line break"):
            format_annotation("c1", annotation)


class TestParseLine:
    def test_splits_record_and_fields(self):
        record, fields = parse_line("CONTIG\tid=c1\theader=c1 x=y")
        assert record == "CONTIG"
        assert fields == {"id": "c1", "header": "c1 x=y"}

    def test_missing_equals(self):
        with pytest.raises(ValueError, match="not in key=value form"):
            parse_line("CONTIG\tid")

    def test_empty_key(self):
        with pytest.raises(ValueError, match="not in key=value form"):
            parse_line("CONTIG\t=value")

    def test_duplicate_key(self):
        with pytest.raises(ValueError, match="Duplicate field 'id'"):
            parse_line("CONTIG\tid=a\tid=b")

    def test_unknown_record_type(self):
        with pytest.raises(ValueError, match="Unknown line type 'FOO'"):
            parse_line("FOO\tid=a")

    def test_empty_line(self):
        with pytest.raises(ValueError, match="Unknown line type ''"):
            parse_line("")


class TestParseTags:
    def test_parses_tags(self):
        assert parse_tags("@HD\tVN:1.0") == {"VN": "1.0"}

    def test_value_may_contain_colons(self):
        assert parse_tags("@PG\tCL:a:b") == {"CL": "a:b"}

    def test_missing_colon(self):
        with pytest.raises(ValueError, match="Malformed header field 'VN'"):
            parse_tags("@HD\tVN")

    def test_tag_must_be_two_characters(self):
        with pytest.raises(ValueError, match="Malformed header field 'V:1'"):
            parse_tags("@HD\tV:1")

    def test_duplicate_tag(self):
        with pytest.raises(ValueError, match="Duplicate header field ID"):
            parse_tags("@PG\tID:a\tID:b")


class TestFormatProgram:
    def test_first_program_call(self):
        line = format_program([], ["metabintools", "import"])
        tags = parse_tags(line)
        assert line.startswith("@PG\t")
        assert tags["ID"] == "metabintools-1"
        assert tags["PN"] == "metabintools"
        assert tags["VN"] == version("metabintools")
        assert tags["CL"] == "metabintools import"
        assert "PP" not in tags

    def test_chains_after_last_program(self):
        first = format_program([], ["metabintools", "import"])
        second = format_program([first], ["metabintools", "x"])
        line = format_program([first, second], ["metabintools", "view"])
        tags = parse_tags(line)
        assert tags["ID"] == "metabintools-3"
        assert tags["PP"] == "metabintools-2"

    def test_next_number_follows_highest_in_use(self):
        previous = [
            "@PG\tID:metabintools-1\tPN:metabintools",
            "@PG\tID:metabintools-3\tPN:metabintools",
        ]
        tags = parse_tags(format_program(previous, ["metabintools"]))
        assert tags["ID"] == "metabintools-4"
        assert tags["PP"] == "metabintools-3"

    def test_records_utc_timestamp(self):
        tags = parse_tags(format_program([], ["metabintools"]))
        assert re.fullmatch(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z", tags["DT"])

    def test_command_line_is_sanitised(self):
        line = format_program([], ["metabintools", "a\tb", "c\nd\re"])
        assert parse_tags(line)["CL"] == "metabintools a b c d e"
        assert len(line.split("\t")) == 6


class TestContigFromFields:
    def test_missing_required_field(self):
        with pytest.raises(ValueError, match="CONTIG line is missing header"):
            contig_from_fields({"id": "c1", "sequence_length": "4"}, None)

    def test_gc_computed_from_sequence(self):
        fields = {"id": "c1", "header": "c1", "sequence_length": "4"}
        assert contig_from_fields(fields, "GGCC").gc == 1.0

    def test_no_sequence(self):
        fields = {"id": "c1", "header": "c1", "sequence_length": "4"}
        contig = contig_from_fields(fields, None)
        assert contig.sequence is None
        assert contig.gc is None

    def test_invalid_sequence_rejected(self):
        fields = {"id": "c1", "header": "c1", "sequence_length": "4"}
        with pytest.raises(ValueError):
            contig_from_fields(fields, "acgt")

    def test_unknown_keys_ignored(self):
        fields = {"id": "c1", "header": "c1", "sequence_length": "4", "extra": "x"}
        assert contig_from_fields(fields, None).id == "c1"


class TestAnnotationFromFields:
    def test_missing_required_field(self):
        fields = _annot_fields()
        del fields["frame"]
        with pytest.raises(ValueError, match="ANNOT line is missing frame"):
            annotation_from_fields(fields)

    def test_attributes_default_to_empty(self):
        assert annotation_from_fields(_annot_fields()).attributes == {}

    def test_invalid_strand_rejected(self):
        with pytest.raises(ValueError, match="strand"):
            annotation_from_fields(_annot_fields(strand="x"))

    def test_end_before_start_rejected(self):
        with pytest.raises(ValueError, match="end must be greater"):
            annotation_from_fields(_annot_fields(start="10", end="1"))


class TestBinFromFields:
    def test_missing_required_field(self):
        with pytest.raises(ValueError, match="BIN line is missing contigs"):
            bin_from_fields({"id": "b1", "import_name": "b1.fa", "group": "g"})

    def test_unknown_keys_ignored(self):
        fields = {
            "id": "b1",
            "import_name": "b1.fa",
            "group": "g",
            "contigs": '["c1"]',
            "bogus": "x",
        }
        assert bin_from_fields(fields).statistics is None


def _pg(*tags: str) -> str:
    return "\t".join(["@PG", *tags])


class TestMergeProgramLines:
    def test_identical_lines_are_kept_once(self):
        line = _pg(
            "ID:metabintools-1", "DT:2026-01-01T00:00:00Z", "CL:metabintools import"
        )
        assert merge_program_lines([[line], [line]]) == [line]

    def test_colliding_ids_are_renumbered_by_timestamp(self):
        later = _pg("ID:metabintools-1", "DT:2026-01-02T00:00:00Z", "CL:later")
        earlier = _pg("ID:metabintools-1", "DT:2026-01-01T00:00:00Z", "CL:earlier")
        assert merge_program_lines([[later], [earlier]]) == [
            _pg("ID:metabintools-1", "DT:2026-01-01T00:00:00Z", "CL:earlier"),
            _pg("ID:metabintools-2", "DT:2026-01-02T00:00:00Z", "CL:later"),
        ]

    def test_pp_follows_each_inputs_own_chain(self):
        x1 = _pg("ID:metabintools-1", "DT:2026-01-03T00:00:00Z", "CL:x1")
        x2 = _pg(
            "ID:metabintools-2",
            "PP:metabintools-1",
            "DT:2026-01-04T00:00:00Z",
            "CL:x2",
        )
        y1 = _pg("ID:metabintools-1", "DT:2026-01-01T00:00:00Z", "CL:y1")
        y2 = _pg(
            "ID:metabintools-2",
            "PP:metabintools-1",
            "DT:2026-01-02T00:00:00Z",
            "CL:y2",
        )
        assert merge_program_lines([[x1, x2], [y1, y2]]) == [
            _pg("ID:metabintools-1", "DT:2026-01-01T00:00:00Z", "CL:y1"),
            _pg(
                "ID:metabintools-2",
                "PP:metabintools-1",
                "DT:2026-01-02T00:00:00Z",
                "CL:y2",
            ),
            _pg("ID:metabintools-3", "DT:2026-01-03T00:00:00Z", "CL:x1"),
            _pg(
                "ID:metabintools-4",
                "PP:metabintools-3",
                "DT:2026-01-04T00:00:00Z",
                "CL:x2",
            ),
        ]

    def test_lines_without_timestamp_sort_first(self):
        dated = _pg("ID:metabintools-1", "DT:2026-01-01T00:00:00Z", "CL:dated")
        undated = _pg("ID:metabintools-1", "CL:undated")
        assert merge_program_lines([[dated], [undated]]) == [
            _pg("ID:metabintools-1", "CL:undated"),
            _pg("ID:metabintools-2", "DT:2026-01-01T00:00:00Z", "CL:dated"),
        ]

    def test_no_inputs_give_no_lines(self):
        assert merge_program_lines([]) == []
        assert merge_program_lines([[], []]) == []

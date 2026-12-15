import pytest
from pydantic import ValidationError

from metabintools.import_data.taxonomy import TaxonomyReader


@pytest.fixture
def ncbi_taxonomy_file(tmp_path):
    taxonomy_file = tmp_path / "taxonomy.tsv"
    taxonomy_file.write_text(
        "Genome ID\tMajority vote NCBI classification\nbin1.fa\tUnclassified\n"
    )
    return taxonomy_file


def test_gtdbtk_ncbi_unclassified_bins_are_read_as_unknown(ncbi_taxonomy_file):
    taxonomy = TaxonomyReader._read_taxonomy_file(
        ncbi_taxonomy_file,
        "Genome ID",
        "Majority vote NCBI classification",
        "ncbi",
        map_unclassified_to_unknown=True,
    )

    assert taxonomy["bin1"].tax_classification == "unknown"


def test_unclassified_is_rejected_without_mapping(ncbi_taxonomy_file):
    with pytest.raises(ValidationError):
        TaxonomyReader._read_taxonomy_file(
            ncbi_taxonomy_file,
            "Genome ID",
            "Majority vote NCBI classification",
            "ncbi",
        )

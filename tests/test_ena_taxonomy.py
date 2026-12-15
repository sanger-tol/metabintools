"""Tests for ENA submittable taxon lookup and its caching, with requests mocked."""

import warnings
from collections import Counter

import pytest

from metabintools.dataclasses.bin_taxonomy import BinTaxonomy
from metabintools.ena_taxonomy import ena_taxonomy
from metabintools.ena_taxonomy.ena_taxonomy import EnaSubmittableTaxonomy
from metabintools.import_data.taxonomy import TaxonomyReader


class FakeResponse:
    def __init__(self, payload):
        self._payload = payload

    def raise_for_status(self):
        pass

    def json(self):
        return self._payload


@pytest.fixture(autouse=True)
def clear_caches():
    EnaSubmittableTaxonomy._query_cache.clear()
    EnaSubmittableTaxonomy._suggest_cache.clear()
    EnaSubmittableTaxonomy._lineage_cache.clear()
    yield
    EnaSubmittableTaxonomy._query_cache.clear()
    EnaSubmittableTaxonomy._suggest_cache.clear()
    EnaSubmittableTaxonomy._lineage_cache.clear()


@pytest.fixture
def fake_ena(monkeypatch):
    """Patch requests.get; returns a dict of request URLs and a route table."""
    requested = Counter()
    routes = {
        "suggest-for-submission/Bacteroides sp.": [
            {"taxId": "1", "scientificName": "Bacteroides sp."}
        ],
    }

    def fake_get(url):
        requested[url] += 1
        key = url.split("/rest/")[1]
        return FakeResponse(routes.get(key, []))

    monkeypatch.setattr(ena_taxonomy.requests, "get", fake_get)
    return {"requested": requested, "routes": routes}


def lineage(genus: str, species: str) -> str:
    return (
        "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;"
        f"f__Bacteroidaceae;g__{genus};s__{species}"
    )


def test_species_miss_falls_back_to_genus(fake_ena):
    result = EnaSubmittableTaxonomy().ena_suggest_lineage_taxid(
        lineage("Bacteroides", "Bacteroides fragilis")
    )

    assert result == {"taxId": 1, "scientificName": "Bacteroides sp."}


def test_higher_level_lookups_are_cached_across_lineages(fake_ena):
    requested = fake_ena["requested"]

    for genus in ["Genus1", "Genus2"]:
        with pytest.raises(ValueError):
            EnaSubmittableTaxonomy().ena_suggest_lineage_taxid(
                lineage(genus, f"{genus} sp1")
            )

    phylum_requests = {
        url: count for url, count in requested.items() if "Bacteroidota" in url
    }
    assert phylum_requests, "expected phylum-level requests to be made"
    assert all(count == 1 for count in phylum_requests.values())


def test_repeated_lineage_makes_no_new_requests(fake_ena):
    requested = fake_ena["requested"]
    taxonomy = EnaSubmittableTaxonomy()

    first = taxonomy.ena_suggest_lineage_taxid(
        lineage("Bacteroides", "Bacteroides fragilis")
    )
    calls_after_first = sum(requested.values())
    second = taxonomy.ena_suggest_lineage_taxid(
        lineage("Bacteroides", "Bacteroides fragilis")
    )

    assert second == first
    assert sum(requested.values()) == calls_after_first


def test_bin_taxonomy_serialises_ena_taxid_without_warning(fake_ena):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        taxonomy = BinTaxonomy(
            tax_source="ncbi",
            tax_classification=lineage("Bacteroides", "Bacteroides fragilis"),
        )
        taxonomy.lookup_submittable_taxon()
        payload = taxonomy.model_dump_json()

    assert taxonomy.taxid == 1
    assert '"taxid":1' in payload


def test_reading_bin_taxonomy_does_not_query_ena(fake_ena):
    BinTaxonomy.model_validate(
        {
            "tax_source": "ncbi",
            "tax_classification": lineage("Bacteroides", "Bacteroides fragilis"),
        }
    )

    assert not fake_ena["requested"]


def test_unknown_ncbi_taxonomy_is_not_looked_up(monkeypatch):
    lookups = []

    def record_lookup(self, lineage):
        lookups.append(lineage)
        raise ValueError("should not be called")

    monkeypatch.setattr(
        EnaSubmittableTaxonomy, "ena_suggest_lineage_taxid", record_lookup
    )
    taxonomy = BinTaxonomy(tax_source="ncbi", tax_classification="unknown")

    taxonomy.lookup_submittable_taxon()

    assert lookups == []


def test_ncbi_taxonomy_import_looks_up_submittable_taxon(fake_ena, tmp_path):
    path = tmp_path / "gtdbtk_ncbi.tsv"
    path.write_text(
        "Genome ID\tMajority vote NCBI classification\n"
        f"bin1\t{lineage('Bacteroides', 'Bacteroides fragilis')}\n"
    )

    taxonomy = TaxonomyReader._read_taxonomy_file(
        path, "Genome ID", "Majority vote NCBI classification", "ncbi"
    )

    assert taxonomy["bin1"].taxid == 1
    assert taxonomy["bin1"].taxon_name == "Bacteroides sp."

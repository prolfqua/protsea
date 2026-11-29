"""Producer documents conform to the schema and survive the model round trip unchanged."""

import copy
import gzip
import json
from importlib.resources import files
from pathlib import Path
from typing import cast

import pytest
from jsonschema import Draft202012Validator, ValidationError, validate

from protsea.enrichment import GSEAResult

DATA = Path(__file__).parent / "data"
# prophosqua's PTM-SEA and Kinase GSEA (protseaR), ptm-pipeline's MEA (kinase-library),
# and a stringdbpy native fixture without running scores.
DOCUMENTS = [
    "result_ptm_sea.json.gz",
    "result_kinase_gsea.json.gz",
    "result_mea.json.gz",
    "stringdbpy_native_gsea.json",
]
SCHEMA = cast(
    dict[str, object],
    json.loads(files("protsea").joinpath("gsea_result.schema.json").read_text()),
)


def _load(name: str) -> dict[str, object]:
    path = DATA / name
    raw = path.read_bytes()
    text = gzip.decompress(raw).decode() if path.suffix == ".gz" else raw.decode()
    return cast(dict[str, object], json.loads(text))


def _validate(document: dict[str, object]) -> None:
    validate(document, SCHEMA, cls=Draft202012Validator)


@pytest.mark.parametrize("name", DOCUMENTS)
def test_producer_document_conforms_to_schema(name: str) -> None:
    _validate(_load(name))


@pytest.mark.parametrize("name", DOCUMENTS)
def test_round_trip_keeps_every_field(name: str) -> None:
    document = _load(name)
    assert GSEAResult.from_dict(document).to_dict() == document


def _first_term(document: dict[str, object]) -> dict[str, object]:
    data = cast(dict[str, dict[str, object]], document["data"])
    contrast = next(iter(data.values()))
    categories = cast(dict[str, dict[str, object]], contrast["categories"])
    category = next(c for c in categories.values() if c["terms"])
    return cast(list[dict[str, object]], category["terms"])[0]


def test_schema_rejects_a_term_without_fdr() -> None:
    document = copy.deepcopy(_load("result_mea.json.gz"))
    del _first_term(document)["fdr"]
    with pytest.raises(ValidationError, match="'fdr' is a required property"):
        _validate(document)


def test_schema_rejects_an_unknown_term_field() -> None:
    document = copy.deepcopy(_load("result_mea.json.gz"))
    _first_term(document)["nes"] = 1.0
    with pytest.raises(ValidationError, match="'nes' was unexpected"):
        _validate(document)


def test_metadata_and_links_survive_round_trip(tmp_path: Path) -> None:
    document = _load("result_ptm_sea.json.gz")
    contrast = next(iter(cast(dict[str, object], document["data"])))
    document["metadata"] = {"workunit_id": "WU1", "species": 9606, "fdr": 0.25}
    document["links"] = {contrast: "https://example.org/result"}
    _validate(document)
    result = GSEAResult.from_dict(document)
    assert result.metadata == {"workunit_id": "WU1", "species": 9606, "fdr": 0.25}
    path = result.to_json(tmp_path / "result.json")
    assert GSEAResult.from_json(path).to_dict() == document

"""Behaviour of the typed model beyond the document round trip."""

import pytest

from protsea.enrichment import CategoryGSEA, GSEAResult, MultiCategoryGSEA, TermGSEA
from protsea.json_boundary import InvalidModelDocument
from protsea.ranks import GeneHit, GenePool, RankList


def _pool() -> GenePool:
    return GenePool(
        entries={
            "p1": GeneHit("p1", "A", "P00001", 2.0, 1),
            "p2": GeneHit("p2", "B", "P00002", -1.0, 3),
        }
    )


def _term(gene_ids: tuple[str, ...] = ("p1", "p2")) -> TermGSEA:
    return TermGSEA(
        term_id="T1",
        category="Cat",
        description="term one",
        enrichment_score=0.5,
        direction="top",
        fdr=0.01,
        method="ks",
        genes_mapped=2,
        genes_in_set=4,
        gene_ids=gene_ids,
    )


def _result() -> GSEAResult:
    pool = _pool()
    category = CategoryGSEA(category="Cat", contrast="A_vs_B", gene_pool=pool, terms=(_term(),))
    contrast = MultiCategoryGSEA(contrast="A_vs_B", gene_pool=pool, categories={"Cat": category})
    ranks = RankList(contrast="A_vs_B", entries={"P00001": 2.0, "P00002": -1.0, "P00003": 0.5})
    return GSEAResult(data={"A_vs_B": contrast}, rank_lists={"A_vs_B": ranks})


def test_category_rejects_terms_with_unknown_proteins() -> None:
    with pytest.raises(ValueError, match="unknown protein_ids"):
        CategoryGSEA(category="Cat", contrast="A", gene_pool=_pool(), terms=(_term(("p9",)),))


def test_rank_list_rejects_non_numeric_scores() -> None:
    with pytest.raises(InvalidModelDocument, match="must be numeric"):
        RankList.from_dict({"contrast": "A", "entries": {"x": "high"}})


def test_document_must_be_an_object() -> None:
    with pytest.raises(InvalidModelDocument, match="must be an object"):
        GSEAResult.from_dict({"data": [], "rank_lists": {}})


def test_term_statistics() -> None:
    pool = _pool()
    term = _term()
    assert term.gene_ratio == 0.5
    assert term.mean_input_value(pool) == 0.5
    assert term.rank_nes(pool, n_input_genes=3) == 0.0
    assert _term(()).mean_input_value(pool) == 0.0
    assert _term(()).rank_nes(pool, n_input_genes=3) == 0.0


def test_gene_pool_lookup() -> None:
    pool = _pool()
    assert pool.n_genes == len(pool) == 2
    assert "p1" in pool
    assert pool["p2"].label == "B"
    assert pool.get("p9") is None
    assert list(pool) == ["p1", "p2"]
    assert [hit.rank for hit in pool.values()] == [1, 3]


def test_result_views() -> None:
    result = _result()
    assert result.contrast_names == ["A_vs_B"]
    assert result.category_names == ["Cat"]
    assert result.get_category("A_vs_B", "Cat").terms[0].term_id == "T1"
    assert result.get_multi_category("A_vs_B").contrast == "A_vs_B"
    assert list(result.get_multi_contrast("Cat").contrasts) == ["A_vs_B"]
    assert result.mapping_efficiency("A_vs_B") == pytest.approx(2 / 3)
    assert result.rank_lists["A_vs_B"].n_genes == 3

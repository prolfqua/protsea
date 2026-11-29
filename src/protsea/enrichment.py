"""Enrichment results of a GSEA document: terms, categories, contrasts and the whole result."""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import cast

from protsea.json_boundary import (
    json_array,
    json_object,
    required_integer,
    required_number,
    required_string,
    string_map,
)
from protsea.ranks import GenePool, JsonObject, RankList


@dataclass(frozen=True, slots=True)
class TermGSEA:
    """One enriched term. Its proteins reference the gene pool of the parent category.

    Attributes:
        term_id: Term identifier, e.g. ``"GO:0006364"`` or a kinase name.
        category: Gene set category, e.g. ``"GO Process"`` or ``"MEA"``.
        description: Term description.
        enrichment_score: Enrichment score as the tool reports it.
        direction: ``"top"``, ``"bottom"`` or ``"both ends"``.
        fdr: False discovery rate.
        method: Method that computed the term, e.g. ``"ks"`` or ``"gseapy"``.
        genes_mapped: Input proteins found in the term.
        genes_in_set: Proteins annotated to the term.
        gene_ids: ``protein_id`` of every mapped member.
        leading_edge_ids: ``protein_id`` of the leading-edge members, when the tool reports them.
    """

    term_id: str
    category: str
    description: str
    enrichment_score: float
    direction: str
    fdr: float
    method: str
    genes_mapped: int
    genes_in_set: int
    gene_ids: tuple[str, ...]
    leading_edge_ids: tuple[str, ...] | None = None

    @property
    def gene_ratio(self) -> float:
        """Fraction of the term's proteins found in the input."""
        return self.genes_mapped / self.genes_in_set if self.genes_in_set > 0 else 0.0

    def mean_input_value(self, gene_pool: GenePool) -> float:
        """Mean ranking score of the term's members, a signed pseudo-NES."""
        hits = [gene_pool[gid] for gid in self.gene_ids if gid in gene_pool]
        if not hits:
            return 0.0
        return sum(h.input_value for h in hits) / len(hits)

    def rank_nes(self, gene_pool: GenePool, n_input_genes: int) -> float:
        """NES from the mean rank of the members, in [-1, 1]; +1 means all at the top."""
        hits = [gene_pool[gid] for gid in self.gene_ids if gid in gene_pool]
        if not hits:
            return 0.0
        mean_rank = sum(h.rank for h in hits) / len(hits)
        return 1.0 - 2.0 * mean_rank / (n_input_genes + 1)

    def to_dict(self) -> JsonObject:
        data: JsonObject = {
            "term_id": self.term_id,
            "category": self.category,
            "description": self.description,
            "enrichment_score": self.enrichment_score,
            "direction": self.direction,
            "fdr": self.fdr,
            "method": self.method,
            "genes_mapped": self.genes_mapped,
            "genes_in_set": self.genes_in_set,
            "gene_ids": list(self.gene_ids),
        }
        if self.leading_edge_ids is not None:
            data["leading_edge_ids"] = list(self.leading_edge_ids)
        return data

    @classmethod
    def from_dict(cls, data: Mapping[str, object]) -> TermGSEA:
        return cls(
            term_id=required_string(data.get("term_id"), "term_id"),
            category=required_string(data.get("category"), "category"),
            description=required_string(data.get("description"), "description"),
            enrichment_score=required_number(data.get("enrichment_score"), "enrichment_score"),
            direction=required_string(data.get("direction"), "direction"),
            fdr=required_number(data.get("fdr"), "fdr"),
            method=required_string(data.get("method"), "method"),
            genes_mapped=required_integer(data.get("genes_mapped"), "genes_mapped"),
            genes_in_set=required_integer(data.get("genes_in_set"), "genes_in_set"),
            gene_ids=tuple(
                required_string(item, "gene_ids entry")
                for item in json_array(data.get("gene_ids"), "gene_ids")
            ),
            leading_edge_ids=(
                tuple(
                    required_string(item, "leading_edge_ids entry")
                    for item in json_array(data["leading_edge_ids"], "leading_edge_ids")
                )
                if "leading_edge_ids" in data
                else None
            ),
        )


@dataclass(frozen=True, slots=True)
class CategoryGSEA:
    """Enrichment results for one gene set category in one contrast.

    ``gsea_result`` carries the native result of tools that report one (result table, gene
    sets, parameters, running scores, hit positions) as plain JSON, without interpreting it.
    """

    category: str
    contrast: str
    gene_pool: GenePool
    terms: tuple[TermGSEA, ...]
    gsea_result: JsonObject | None = None

    def __post_init__(self) -> None:
        for term in self.terms:
            missing = [gid for gid in term.gene_ids if gid not in self.gene_pool]
            if missing:
                raise ValueError(f"Term {term.term_id}: unknown protein_ids: {missing[:3]}")

    def to_dict(self) -> JsonObject:
        """Serialize the category; its gene pool is stored once per contrast."""
        data: JsonObject = {
            "category": self.category,
            "contrast": self.contrast,
            "terms": [t.to_dict() for t in self.terms],
        }
        if self.gsea_result is not None:
            data["gsea_result"] = self.gsea_result
        return data

    @classmethod
    def from_dict(cls, data: Mapping[str, object], gene_pool: GenePool) -> CategoryGSEA:
        return cls(
            category=required_string(data.get("category"), "category"),
            contrast=required_string(data.get("contrast"), "contrast"),
            gene_pool=gene_pool,
            terms=tuple(
                TermGSEA.from_dict(json_object(term, "term"))
                for term in json_array(data.get("terms"), "terms")
            ),
            gsea_result=(
                cast(JsonObject, json_object(data["gsea_result"], "gsea_result"))
                if "gsea_result" in data
                else None
            ),
        )


@dataclass(frozen=True, slots=True)
class MultiCategoryGSEA:
    """All categories of one contrast, sharing the contrast's gene pool.

    The pool is owned here, not derived from a category, so a contrast without enriched
    terms still serializes.
    """

    contrast: str
    gene_pool: GenePool
    categories: dict[str, CategoryGSEA]

    def to_dict(self) -> JsonObject:
        return {
            "contrast": self.contrast,
            "gene_pool": self.gene_pool.to_dict(),
            "categories": {name: cat.to_dict() for name, cat in self.categories.items()},
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, object]) -> MultiCategoryGSEA:
        gene_pool = GenePool.from_dict(json_object(data.get("gene_pool"), "gene_pool"))
        raw_categories = json_object(data.get("categories"), "categories")
        categories = {
            name: CategoryGSEA.from_dict(json_object(category, f"categories.{name}"), gene_pool)
            for name, category in raw_categories.items()
        }
        return cls(
            contrast=required_string(data.get("contrast"), "contrast"),
            gene_pool=gene_pool,
            categories=categories,
        )


@dataclass(frozen=True, slots=True)
class MultiContrastGSEA:
    """One category across several contrasts, for cross-contrast plots."""

    category: str
    contrasts: dict[str, CategoryGSEA]


@dataclass(frozen=True, slots=True)
class GSEAResult:
    """A complete GSEA document: every contrast and category, with the ranked inputs.

    ``metadata`` is producer-specific run information, kept as plain JSON; ``links`` maps a
    contrast to a result page.
    """

    data: dict[str, MultiCategoryGSEA]
    rank_lists: dict[str, RankList]
    metadata: JsonObject | None = None
    links: dict[str, str] | None = None

    @property
    def contrast_names(self) -> list[str]:
        return list(self.data.keys())

    @property
    def category_names(self) -> list[str]:
        cats: set[str] = set()
        for mc in self.data.values():
            cats.update(mc.categories.keys())
        return sorted(cats)

    def get_category(self, contrast: str, category: str) -> CategoryGSEA:
        return self.data[contrast].categories[category]

    def get_multi_category(self, contrast: str) -> MultiCategoryGSEA:
        return self.data[contrast]

    def get_multi_contrast(self, category: str) -> MultiContrastGSEA:
        contrasts = {
            name: mc.categories[category]
            for name, mc in self.data.items()
            if category in mc.categories
        }
        return MultiContrastGSEA(category=category, contrasts=contrasts)

    def mapping_efficiency(self, contrast: str) -> float:
        """Fraction of the submitted identifiers of a contrast that the tool mapped."""
        rank_list = self.rank_lists[contrast]
        any_category = next(iter(self.data[contrast].categories.values()))
        n_mapped = len(any_category.gene_pool)
        return n_mapped / rank_list.n_genes if rank_list.n_genes > 0 else 0.0

    def to_dict(self) -> JsonObject:
        data: JsonObject = {
            "data": {name: mc.to_dict() for name, mc in self.data.items()},
            "rank_lists": {name: rl.to_dict() for name, rl in self.rank_lists.items()},
        }
        if self.metadata is not None:
            data["metadata"] = self.metadata
        if self.links is not None:
            data["links"] = dict(self.links)
        return data

    @classmethod
    def from_dict(cls, raw: Mapping[str, object]) -> GSEAResult:
        raw_data = json_object(raw.get("data"), "data")
        data = {
            name: MultiCategoryGSEA.from_dict(json_object(value, f"data.{name}"))
            for name, value in raw_data.items()
        }
        raw_rank_lists = json_object(raw.get("rank_lists"), "rank_lists")
        rank_lists = {
            name: RankList.from_dict(json_object(value, f"rank_lists.{name}"))
            for name, value in raw_rank_lists.items()
        }
        metadata = (
            cast(JsonObject, json_object(raw["metadata"], "metadata"))
            if "metadata" in raw
            else None
        )
        raw_links = raw.get("links")
        links = None if raw_links is None else string_map(raw_links, "links")
        return cls(data=data, rank_lists=rank_lists, metadata=metadata, links=links)

    def to_json(self, path: Path) -> Path:
        """Write the document as JSON."""
        with open(path, "w") as f:
            json.dump(self.to_dict(), f)
        return path

    @classmethod
    def from_json(cls, path: Path) -> GSEAResult:
        """Read a document from JSON."""
        with open(path) as f:
            payload: object = json.load(f)
        return cls.from_dict(json_object(payload, "GSEA result"))

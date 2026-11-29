"""Ranked input of a GSEA document: the gene pool and the rank list of each contrast."""

from __future__ import annotations

from collections.abc import Iterator, Mapping, ValuesView
from dataclasses import dataclass

from protsea.json_boundary import (
    json_object,
    required_integer,
    required_number,
    required_string,
)

type JsonValue = str | int | float | bool | list[JsonValue] | dict[str, JsonValue] | None
type JsonObject = dict[str, JsonValue]


@dataclass(frozen=True, slots=True)
class GeneHit:
    """One protein of the ranked input, stored once per contrast in its gene pool.

    Attributes:
        protein_id: Identifier the enrichment tool mapped, e.g. a STRING ID or a sequence window.
        label: Display label, e.g. a gene symbol.
        input_label: Identifier as submitted in the rank list.
        input_value: Ranking score, e.g. a fold change or t-statistic.
        rank: Position in the ranked input, ties included.
    """

    protein_id: str
    label: str
    input_label: str
    input_value: float
    rank: int

    def to_dict(self) -> JsonObject:
        return {
            "protein_id": self.protein_id,
            "label": self.label,
            "input_label": self.input_label,
            "input_value": self.input_value,
            "rank": self.rank,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, object]) -> GeneHit:
        return cls(
            protein_id=required_string(data.get("protein_id"), "protein_id"),
            label=required_string(data.get("label"), "label"),
            input_label=required_string(data.get("input_label"), "input_label"),
            input_value=required_number(data.get("input_value"), "input_value"),
            rank=required_integer(data.get("rank"), "rank"),
        )


@dataclass(frozen=True, slots=True)
class GenePool:
    """Mapped proteins of one contrast, keyed by ``protein_id``.

    Every category of a contrast shares the same pool by reference.
    """

    entries: dict[str, GeneHit]

    @property
    def n_genes(self) -> int:
        return len(self.entries)

    def __contains__(self, protein_id: str) -> bool:
        return protein_id in self.entries

    def __getitem__(self, protein_id: str) -> GeneHit:
        return self.entries[protein_id]

    def __len__(self) -> int:
        return len(self.entries)

    def __iter__(self) -> Iterator[str]:
        return iter(self.entries)

    def values(self) -> ValuesView[GeneHit]:
        return self.entries.values()

    def get(self, protein_id: str, default: GeneHit | None = None) -> GeneHit | None:
        return self.entries.get(protein_id, default)

    def to_dict(self) -> JsonObject:
        return {pid: hit.to_dict() for pid, hit in self.entries.items()}

    @classmethod
    def from_dict(cls, data: Mapping[str, object]) -> GenePool:
        return cls(
            entries={
                protein_id: GeneHit.from_dict(json_object(hit, f"gene_pool.{protein_id}"))
                for protein_id, hit in data.items()
            }
        )


@dataclass(frozen=True, slots=True)
class RankList:
    """The ranked input of one contrast: submitted identifier to ranking score."""

    contrast: str
    entries: dict[str, float]

    @property
    def n_genes(self) -> int:
        return len(self.entries)

    def to_dict(self) -> JsonObject:
        entries: JsonObject = dict(self.entries)
        return {"contrast": self.contrast, "entries": entries}

    @classmethod
    def from_dict(cls, data: Mapping[str, object]) -> RankList:
        raw_entries = json_object(data.get("entries"), "entries")
        return cls(
            contrast=required_string(data.get("contrast"), "contrast"),
            entries={
                identifier: required_number(value, f"entries.{identifier}")
                for identifier, value in raw_entries.items()
            },
        )

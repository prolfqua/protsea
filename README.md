# protsea

Shared JSON exchange format for proteomics GSEA results: the typed Python model and the JSON Schema of the `protsea-gsea-json` document. Its R counterpart is [protseaR](https://github.com/prolfqua/protseaR), which writes and reads the same document and rebuilds clusterProfiler objects from it.

## The document

Per contrast, `data` holds a gene pool (every mapped input protein, stored once) and the enrichment categories with their terms; `rank_lists` holds the ranked input of each contrast. A category may carry the tool's native `gsea_result` (result table, gene sets, parameters, running scores, hit positions), enough to redraw running-score plots without rerunning the enrichment. `metadata` (producer-specific run information) and `links` (contrast to result page) are optional.

Producers: stringdbpy (STRING GSEA), protseaR (fgsea through clusterProfiler, via prophosqua), ptm-pipeline (kinase-library MEA).

## Python

```python
from pathlib import Path

from protsea.enrichment import GSEAResult

result = GSEAResult.from_json(Path("result_ptm_sea.json"))
category = result.get_category("A_vs_B", "PTMSEA")
result.to_json(Path("copy.json"))
```

`to_dict()` and `from_dict()` convert every model class to and from plain JSON values; `from_dict()` checks the shape it reads.

## Schema

`src/protsea/gsea_result.schema.json` (JSON Schema 2020-12) is the contract every producer is tested against. Load it with `importlib.resources.files("protsea").joinpath("gsea_result.schema.json")`.

## Development

`make check` runs formatting, lint, strict Pyright, dependency checks, tests and the build.

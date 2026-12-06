# Environment notes

## Recorded analysis runtimes

- R 4.6.1, as recorded in analysis script headers and the E4 run log.
- Python 3.12 for single-cell processing.
- Archive packaging Python: 3.12.13.

## Python packages available during packaging

| Package | Version |
|---|---|
| pandas | 3.0.1 |
| numpy | 2.3.5 |
| python-docx | 1.2.0 |
| openpyxl | 3.1.5 |
| pypdf | 6.10.0 |
| Pillow | 12.2.0 |

## Required R package families

`survival`, `survminer`, `GSVA`, `WGCNA`, `dynamicTreeCut`, `igraph`,
`data.table`, `ggplot2`, `clusterProfiler`, `metafor` where applicable.

## Limitation

The complete R package version set and the original single-cell environment
were not persisted as a lock file. They should be captured from the analysis
environment before final DOI publication if exact byte-level regeneration is
required.

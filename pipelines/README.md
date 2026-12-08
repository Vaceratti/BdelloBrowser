# Reanalysis pipelines behind the values embedded in BdelloBrowser

- `kleb_deseq2_pipeline.py` - reanalysis of the *Klebsiella pneumoniae* predation time course (GEO GSE112863) with
  PyDESeq2 0.5.4, each timepoint against 0 minutes.
- `gsea/` - precomputed gene set enrichment (fgsea 1.32.2, multilevel, eps = 0, seed 42; R packages fgsea,
  BiocParallel, jsonlite). Steps, versions and validation are described in `gsea/README.md`.

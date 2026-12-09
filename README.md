# BdelloBrowser

Interactive multi-omics browser for *Bdellovibrio bacteriovorus* HD100: genome, proteome,
transcriptomes, genetics and literature in a single static HTML file, with no backend required.

**Live version:** https://vaceratti.github.io/BdelloBrowser/

**Archived releases (Zenodo):** https://doi.org/10.5281/zenodo.24971704 (concept DOI, resolves to the latest version; each release also has its own version DOI)

## What it does

One card per gene, covering all 3645 annotated loci, combining:

- Genome annotation (RefSeq GCF_000196175.1) and the UniProt reference proteome UP000008080
- Proteome dynamics across the predatory cycle, 11 timepoints, 2195 quantified proteins (Lai et al. 2025)
- Secretome of killed but uninvaded prey, 440 proteins (Tyson et al. 2024)
- Attack-phase and growth-phase transcriptome, with transcription start sites and small RNAs (Karunker et al. 2013)
- Transcriptome across the predatory cycle on *Klebsiella pneumoniae* prey, reanalyzed here (GEO GSE112863, unpublished)
- Five further published transcriptomes, each reanalyzed with one pipeline per data type
  (Dwidar et al. 2015, 2017, 2021; Im et al. 2018; Lambert et al. 2010)
- Tn-seq essentiality and predation fitness (Duncan et al. 2019)
- Cyclic di-GMP binding candidates (Rotem et al. 2016)
- Genome-scale metabolic model iCH457 (Herencias et al. 2020)
- COG categories, Gene Ontology terms with evidence type, InterPro domains, AlphaFold models,
  STRING networks, and links to UniProt, RefSeq and the PDB
- A curated literature index of 657 publications, 94 of them curated at the gene level and linked
  to 418 loci
- Genome-wide views: a sortable table with per-column filters, volcano and scatter plots, a gene
  basket, and precomputed gene set enrichment for every timepoint and contrast

## Usage

Open `index.html` directly in a browser, or visit the live link above. No installation and no
account are needed. All data are embedded in the file, so it works offline; only the live UniProt,
STRING, AlphaFold and PDB lookups need an internet connection.

## Data and citations

Full citations for all integrated datasets are in the tool's own **Methodology** tab, which also
documents the reanalysis pipelines, thresholds and known limitations.

The *K. pneumoniae* predation time course (GEO GSE112863) has no accompanying publication and is
included with the permission of its depositor, Robert J. Mitchell (UNIST). Please contact him
before reusing it. Third-party datasets remain subject to the terms of their original publications
and must be cited individually.

## Repository contents

- `index.html` - the browser itself, with all data embedded (the version number is shown under Methodology → Version)
- `analysis/` - scripts that reproduce the hydrolase case study of the manuscript (gene sets, statistics, Fig. 2)
- `pipelines/` - the *K. pneumoniae* DESeq2 reanalysis and the precomputed gene set enrichment (fgsea) pipeline

## License

The code is released under the MIT License (see `LICENSE`). The MIT License covers the code only;
the embedded third-party datasets keep the terms of their original sources.

## How to cite

If you use BdelloBrowser, please cite the archived release (metadata in `CITATION.cff`):

Milcarz K, Zakrzewska-Czerwińska J. 2026. BdelloBrowser: an integrated multi-omics browser for the
predatory bacterium *Bdellovibrio bacteriovorus* [software]. Zenodo. https://doi.org/10.5281/zenodo.24971704

A manuscript describing the resource has been submitted.

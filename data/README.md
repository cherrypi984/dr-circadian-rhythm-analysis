# data/

This folder only holds `bindea_24_immune_cells.gmt`, the 24 immune-cell signatures (Bindea et al. 2013) used for the ssGSEA step.

Everything else is downloaded when you run `DR_circadian_pipeline_complete.R` for the first time:

- GEO dataset GSE160306 (counts) -> `data/GSE160306/`
- Comparative Toxicogenomics Database chemical-gene interactions -> `data/CTD_chem_gene_ixns.csv.gz` (about 44 MB)

These files are not tracked in git (see `.gitignore`).

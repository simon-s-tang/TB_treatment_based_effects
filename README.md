# Treatment-associated remodeling of gene expression, splicing, and polyadenylation in tuberculosis

Analysis code investigating the shifts in gene expression, splicing, and polyadenylation in PBMC bulk RNA-seq taken before and after tuberculosis treatment.

For the snakemake pipeline used to quantify these three gene regulatory layers from the raw sequencing files, see Trident (https://github.com/simon-s-tang/trident).

## Repository layout

```
0_Input.Rmd                       public reference files and protein-domain inputs
1_DGE.Rmd                         differential gene expression
2_AS.Rmd                          alternative splicing
3_APA.Rmd                         alternative polyadenylation
4_integrated_analysis.Rmd         comparison of the three layers
4_integrated_analysis_plot_4B.py  Figure 4B
4_integrated_analysis_plot_4C.py  Figure 4C
5_DIABLO.Rmd                      multi-layer integration
renv.lock                         exact versions of all R packages
LICENSE                           GPL-3.0
input/                            input files (see Data)
  1_DGE/  2_AS/  3_APA/
output/                           output files
  1_DGE/  2_AS/  3_APA/               hand-off files read by later sections
  figures/                            one SVG per panel
  tables/                             supplementary tables (.xlsx)
```

## Data

Processed patient-level data and the poly(A)-site annotation are available on Zenodo (DOI: 10.5281/zenodo.24941960). Due to patient privacy and consent requirements, the raw sequencing data generated in this study are not publicly available (see Data availability statement in publication).

## How to run

**Prerequisites.** R 4.4.2 with Bioconductor 3.20, the packages listed in `renv.lock`, and pandoc
(bundled with RStudio). Python 3.10 or later with pandas 2.3, rmats2sashimiplot 3.0.0, samtools 1.21, and matplotlib 3.10.1.

**Reference files.** `0_Input.Rmd` downloads the MSigDB, TargetScan, miR-Blood, TarBase,
and POSTAR2 files and builds the protein-domain inputs. Run from the repo root:

```
Rscript -e 'rmarkdown::render("0_Input.Rmd")'
```

**Analysis.** The sections run in order, each from the repo root:

```
Rscript -e 'rmarkdown::render("1_DGE.Rmd")'
Rscript -e 'rmarkdown::render("2_AS.Rmd")'
Rscript -e 'rmarkdown::render("3_APA.Rmd")'
Rscript -e 'rmarkdown::render("4_integrated_analysis.Rmd")'
Rscript -e 'rmarkdown::render("5_DIABLO.Rmd")'
```

Figures 4B and 4C are made separately. Set `RMATS_DIR` to `input/2_AS` (and, for 4B, the BAM lists)
at the top of each script, then run from the repo root:

```
python3 4_integrated_analysis_plot_4B.py
python3 4_integrated_analysis_plot_4C.py
```

## Citation, archive and licence

- Citation: [Tang S, Zaragoza-Infante L, Fournier L, Xu ZM, Ait Oumelloul M, Hella J, Luisier R, Reither K, Gagneux S, Portevin D, Fellay J. Treatment-associated remodeling of gene expression, splicing, and polyadenylation in tuberculosis. medRxiv 2026.11.26.26368852 (2026). https://doi.org/10.64898/2026.11.26.26368852]
- Zenodo DOI: [10.5281/zenodo.24941960]
- Licence: GPL-3.0 (see `LICENSE`)

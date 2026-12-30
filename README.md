# Spatial transcriptomics of pre- and postmenopausal breast cancer

**[View the full report](https://sean-otoole.github.io/BRCA_2024/)** (about 69 MB, so it may take a moment to load)

> **Note:** The raw data are excluded for confidentiality reasons, so this repository is not intended to run on its own. It is shared as a portfolio piece documenting past work.

Premenopausal patients often present with more aggressive breast tumors than postmenopausal patients. This project uses 10x Visium spatial transcriptomics from eight tumor samples (four premenopausal, four postmenopausal) to ask whether double-negative B cells, also known as atypical memory B cells, are more enriched in premenopausal tumors.

The analysis is written in Python and R, and an R Markdown document ties it together into a single HTML report.

## Main finding

Similarity to the double-negative B cell profile was shifted between the two groups, in a direction that suggests more of these cells in premenopausal tumors. Of all the B cell subtypes tested, this one had the largest shift (measured by earth mover's distance).

The result is suggestive, not conclusive. Differences between sample averages were not significant, and an independent gene signature analysis did not corroborate the shift. The report discusses these limits and possible follow-ups.

## How the report is produced

Everything is driven by `BRCA_report.Rmd`, which runs the steps below in order. All of these scripts are in `BRCA_2024_pipeline/`.

**1. Python pipeline: `visiumPythonPipeline.py`**

1. `acquirePseudoBulkRef.py` builds an average expression profile for each major cell type from a published breast cancer single-cell dataset ([Wu et al., 2021](https://www.nature.com/articles/s41588-021-00911-1)).
2. `getRSigs.py` loads the immune gene signatures and converts Ensembl IDs to gene symbols.
3. Each sample then goes through four scripts:
   - `preProcessPipeline.py`: quality control, normalization, clustering and CellTypist cell type annotation
   - `applyCosineScores.py`: cosine similarity between each spot and each reference cell type
   - `applyImageMask.py`: restricts the data to tumor regions outlined by pathologists
   - `pyAUCell.py`: scores each spot for every gene signature
4. The samples are compared with bulk RNA-seq data (PCA and k-means), cell type proportions are plotted, and `geneSigCosSimHeatmap.py` correlates signature scores with cell type similarity. The processed samples are saved for use in R.

**2. R pipeline: `visiumRPipeline.r`**

1. The samples are merged into one Seurat object, together with the scores calculated in Python.
2. `sctransform.r` normalizes the merged data, regressing out technical and sample effects, then runs PCA and UMAP.
3. `ma_et_al_ref_analysis.r` scores each spot against B cell subtypes from [Ma et al., 2024](https://www.science.org/doi/abs/10.1126/science.adj4857), checks the double-negative B cell score on held-out reference cells, and compares the pre- and postmenopausal distributions using earth mover's distance.

**3. Figures and report: `BRCA_report.Rmd`**

1. `summary_stats.r` plots the quality metrics for each sample.
2. `spatial_metric_description.r` draws the spatial maps and pre/post comparisons for each metric of interest.
3. The report is written to `reports/BRCA_report.html`. The copy at the repository root, `index.html`, adds an analytics tag and is the page served by GitHub Pages.

## Repository structure

```
├── index.html                          Published report (GitHub Pages)
├── BRCA_2024_pipeline/                 Main pipeline
│   ├── BRCA_report.Rmd                 Report source and entry point
│   ├── visiumPythonPipeline.py         Runs the Python steps
│   ├── acquirePseudoBulkRef.py         Reference cell type profiles
│   ├── getRSigs.py                     Gene signature loading
│   ├── preProcessPipeline.py           QC, normalization, annotation
│   ├── applyCosineScores.py            Cell type similarity scores
│   ├── helpFuncs.py                    Cosine similarity function
│   ├── applyImageMask.py               Tumor region filtering
│   ├── pyAUCell.py                     Gene signature scoring
│   ├── geneSigCosSimHeatmap.py         Signature vs. cell type heatmaps
│   ├── visiumRPipeline.r               Runs the R steps
│   ├── sctransform.r                   Normalization of merged samples
│   ├── ma_et_al_ref_analysis.r         B cell subtype analysis
│   ├── summary_stats.r                 Quality metric plots
│   ├── spatial_metric_description.r    Spatial maps and group comparisons
│   ├── gene_signatures/                Signature gene lists and bulk scores
│   ├── reports/                        Rendered report
│   └── deprecated_scripts/             Earlier approaches, no longer used
├── BRCA_scripts/                       Early prototypes of the pipeline
├── figures/                            Cell type similarity figures (PDF)
└── gene_signatures/                    Gene signature lists and reference page
```

## Running the pipeline

The raw data are not included (see the note at the top). With the data in place, the report is rendered from inside `BRCA_2024_pipeline/`:

```
Rscript -e "rmarkdown::render('BRCA_report.Rmd', output_format = 'prettydoc::html_pretty', output_dir = 'reports', params = list(run_python_script = TRUE))"
```

By default, `run_python_script` is `FALSE` and the report reuses saved Python results. The setting above runs everything from the start.

The scripts expect:

- **Visium data** in `/tmp/work/Visium/` (this path is set in `preProcessPipeline.py` and `visiumRPipeline.r`)
- **Inputs** in `BRCA_2024_pipeline/`: the two published datasets in `references/`, and the tumor masks in `image_masks/`
- **Output folders** in `BRCA_2024_pipeline/`: `objects/`, `results/` and `figures/`, which also holds the pathologist outline image used in the report

Main packages:

- **Python:** scanpy, squidpy, celltypist, decoupler, scvi-tools, SimpleITK, scikit-learn, rpy2, pyreadr, mygene
- **R:** Seurat, sceasy, reticulate, transport, ggplot2, patchwork, rmarkdown, prettydoc

## License
Most of this repository is unlicensed and not covered by any particular license.

`pyAUCell.py` is the exception: it is a simplified, reduced-scope reimplementation of the core method used in [AUCell](https://github.com/aertslab/AUCell) (Sara Aibar & Stein Aerts, Laboratory of Computational Biology, VIB-KU Leuven Center for Brain & Disease Research), originally distributed via [Bioconductor](https://bioconductor.org/packages/AUCell) under GPL-3.0. As a derivative work, this file is licensed under **GPL-3.0-only**, see [LICENSE-pyAUCell.txt](./BRCA_2024_pipeline/LICENSE-pyAUCell.txt) for the full text.

Note: the [aertslab/AUCell GitHub repository](https://github.com/aertslab/AUCell) does not contain a `LICENSE` file; the GPL-3.0 designation is documented in the package's `DESCRIPTION` field and on its [Bioconductor](https://bioconductor.org/packages/AUCell) listing.

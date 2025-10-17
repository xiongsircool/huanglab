# hu_reasearch_data_1017

Analysis workflow for the dark/light ChIP/IP experiments with Arabidopsis (_Arabidopsis thaliana_) replicates.

## Directory layout
- `data/raw/` — original peak annotation tables (`*_peaks_annotation.txt`).
- `scripts/` — analysis scripts (`run_analysis.R`).
- `results/` — output tables and GO enrichment plots (created by the script).

## R environment
The workflow relies on base R plus a few CRAN/Bioconductor packages:

Base环境如已自带R 4.3+及以下包即可直接运行；若需独立环境，可通过conda安装：

```bash
conda create -n hu1017-r \
  r-base=4.3 \
  r-tidyverse \
  bioconductor-org.attair.db \
  bioconductor-go.db \
  -c conda-forge -c bioconda
conda activate hu1017-r
```

或者在R里安装：

```r
install.packages("tidyverse")
BiocManager::install(c("org.At.tair.db", "GO.db"))
```

## Running the analysis

```bash
Rscript scripts/run_analysis.R [input_dir] [output_dir]
```

- `input_dir` (optional): defaults to `data/raw/`.
- `output_dir` (optional): defaults to `results/`.

The script performs:
1. Finds genes shared by biological replicates within each condition (dark, light).
2. Compiles annotation tables for the shared genes, enriched with TAIR symbol/description.
3. Runs GO enrichment (BP/MF/CC) via超几何检验，为每个条件独立输出表格和点图。

## Outputs
For each condition (`dark`, `light`), the script writes to `results/`:
- `{condition}_common_genes.txt` — TAIR IDs only.
- `{condition}_common_genes_summary.tsv` — one row per shared gene with merged annotations.
- `{condition}_common_genes_detailed.tsv` — per-replicate rows.
- `{condition}_go_{bp|mf|cc}.tsv` — GO enrichment tables (if significant terms are found).
- `{condition}_go_{bp|mf|cc}_dotplot.pdf` — visualisations of the enrichment results.

Repeat runs will overwrite previous files with the same names.

# STmut-downstream_processing

Downstream R scripts for processing output from **STmut** and **STmut-hires** to categorise tumor/normal spots, identify clonal structure, cluster spots, and produce projection-ready files for Visium and Visium HD (high-resolution) spatial transcriptomics data.

---

## Overview

This repository contains 10 R scripts that form a post-processing pipeline after running either:

- [STmut](https://github.com/limin321/stmut) — for standard 10x Visium data
- [STmut-hires](https://github.com/limin321/stmut-hires) — for Visium HD (high-resolution / binned) data

Scripts are paired: a base version for standard Visium and a `_hires` version for Visium HD, with the key difference being that hires scripts read Parquet format files and use `main_barcode` / `merged_barcodes` column names instead of `spot` / `barcodes`.

The overall workflow proceeds in four stages:

```
STmut / STmut-hires output
        │
        ▼
[1] Categorise bins (tumor / normal / unclear)
    cassSumm_cat_ROC.R  |  cassSumm_cat_ROC_hires.R
        │
        ▼
[2] Reorder CDT heatmap & produce clone-level projections
    reorder_cdt_file.R  |  reorder_cdt_file_hires.R
        │
        ▼
[3] Cluster UMAP visualisation
    cluster_tumor_umap.R
        │
        ▼
[4] Arm-level CNV averages per clone / per sample
    ST_RNA_median_armlevel_clones_v2.R
    ST_RNA_median_armlevel_clones_hires_simplfied_v2.R
    ST_RNA_median_armlevel_clones_aggregate_samples_v2.R
        │
        ▼
[5] DNA–RNA combined panel template
    panelA_rna_dna_combined_template.R
    panelA_rna_dna_combined_template_hires.R
```

---

## Requirements

All scripts install missing CRAN packages automatically. The following R packages are used across the pipeline:

| Package | Purpose |
|---|---|
| `data.table` | Fast file I/O and data manipulation |
| `dplyr` | Data wrangling |
| `ggplot2` | Plotting |
| `optparse` | Command-line argument parsing |
| `pROC` | ROC analysis and AUC computation |
| `ComplexHeatmap` | CNV heatmap generation |
| `circlize` | Color scale for heatmaps |
| `RColorBrewer` | Color palettes |
| `ggrepel` | Non-overlapping labels on UMAP |
| `matrixStats` | Weighted row means |
| `arrow` | Reading Parquet files (hires scripts only) |
| `tools` | File extension utilities |

Install Bioconductor packages manually if needed:
```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("ComplexHeatmap")
```

---

## Script Reference

### 1. `cassSumm_cat_ROC.R` — Tumor Categorisation (Visium)

**Purpose:** Takes the STmut `cassSumm` file and uses ROC analysis (Youden's index) on the CNV score to determine an optimal cutoff for classifying spots into tumor categories. Outputs a file suitable for projection in 10x Loupe Browser.

**Upstream tool:** STmut ([stmut](https://github.com/limin321/stmut))

**Usage:**
```bash
Rscript cassSumm_cat_ROC.R \
  -c cassSumm.tsv \
  -b BarcodeLegend.csv \
  -g graph_based_clusters.csv \
  -a annotation.csv \
  -o output/prefix
```

**Arguments:**

| Flag | Description |
|---|---|
| `-c` / `--cassSumm` | `cassSumm` file from STmut output |
| `-b` / `--barleg` | Barcode legend file from STmut |
| `-g` / `--graph_based` | Graph-based cluster file from Loupe Browser export |
| `-a` / `--annotation` | Annotation CSV with columns `cluster` and `annotate` (tumor/normal labels) |
| `-o` / `--output` | Output file prefix (including directory path) |

**Outputs:**
- `<prefix>_CNVscore_FDR_category.png` — scatter plot of CNV score vs FDR coloured by category
- `<prefix>_predicted_tumor_call_cloupe_projection.csv` — barcode-level category for Loupe Browser import
- `<prefix>_predicted_tumor_call_wholeFile.csv` — full merged data table

**Categories assigned:**
- `likely tumor` — CNV score ≥ cutoff AND FDR ≤ 0.05
- `possible tumor` — CNV score ≥ cutoff AND FDR < 0.1
- `unclear` — CNV score > 0.1 AND FDR ≥ 0.1
- `no tumor` — all other spots

---

### 2. `cassSumm_cat_ROC_hires.R` — Tumor Categorisation (Visium HD)

**Purpose:** Same as `cassSumm_cat_ROC.R` but adapted for Visium HD. Reads the `cassSumm` file in **Parquet** format, handles the `main_barcode` / `merged_barcodes` column naming convention, and additionally outputs a proportion table of predicted categories.

**Upstream tool:** STmut-hires ([stmut-hires](https://github.com/limin321/stmut-hires))

**Usage:**
```bash
Rscript cassSumm_cat_ROC_hires.R \
  -c cassSumm.parquet \
  -b BarcodeLegend.csv \
  -g graph_based_clusters.csv \
  -a annotation.csv \
  -o output/prefix
```

**Arguments:** Same as `cassSumm_cat_ROC.R` above.

**Additional output (vs base version):**
- `<prefix>_projection_proportions.csv` — proportion of bins in each tumor category

---

### 3. `reorder_cdt_file.R` — Reorder CDT Heatmap (Visium)

**Purpose:** Reorders the CNV CDT file output from STmut according to a user-defined cluster ordering, generates a `ComplexHeatmap` CNV heatmap PNG, and produces a clone-level projection CSV for Loupe Browser.

**Upstream tool:** STmut ([stmut](https://github.com/limin321/stmut))

**Usage:**
```bash
Rscript reorder_cdt_file.R \
  -i CNVs_OrganizedByGEcluster_UMIcount.cdt \
  -l BarcodeLegend.csv \
  -a annotation.csv \
  -c cluster_order.txt \
  -o output/prefix
```

**Arguments:**

| Flag | Description |
|---|---|
| `-i` / `--cdt_file` | STmut CDT file (`CNVs_OrganizedByGEcluster_UMIcount.cdt`) |
| `-l` / `--barlegend` | Barcode legend CSV from STmut |
| `-a` / `--annotate` | Annotation file (columns: `cluster`, `annotate`) |
| `-c` / `--order_cluster` | No-header TXT file with two columns: cluster name and clone label (e.g. `tumor`, `normal`) defining the desired display order |
| `-o` / `--output` | Output file prefix |

**Outputs:**
- `<prefix>_reordered.cdt` — CDT file with spots reordered for use in Java TreeView
- `<prefix>_reordered_heatmap.png` — CNV heatmap with chromosome strips and tumor/cluster annotation bars (5000×5000 px)
- `<prefix>_tumorclones_projection.csv` — barcode-to-clone mapping for Loupe Browser

---

### 4. `reorder_cdt_file_hires.R` — Reorder CDT Heatmap (Visium HD)

**Purpose:** Identical logic to `reorder_cdt_file.R` but adapted for Visium HD. Accepts an additional `--cluster_info` argument (cluster CSV from Loupe Browser) and uses `main_barcode` / `merged_barcodes` column conventions. Does **not** write the reordered `.cdt` file (commented out) due to file size considerations.

**Upstream tool:** STmut-hires ([stmut-hires](https://github.com/limin321/stmut-hires))

**Usage:**
```bash
Rscript reorder_cdt_file_hires.R \
  -i CNVs_OrganizedByGEcluster_UMIcount.cdt \
  -l BarcodeLegend.csv \
  -g graph_based_clusters.csv \
  -a annotation.csv \
  -c cluster_order.txt \
  -o output/prefix
```

**Arguments:**

| Flag | Description |
|---|---|
| `-i` / `--cdt_file` | STmut-hires CDT file |
| `-l` / `--barlegend` | Barcode legend CSV from STmut-hires |
| `-g` / `--cluster_info` | Cluster CSV exported from Loupe Browser |
| `-a` / `--annotate` | Annotation file (columns: `cluster`, `annotate`) |
| `-c` / `--order_cluster` | Cluster ordering TXT file (no header; two columns: cluster, clone label) |
| `-o` / `--output` | Output file prefix |

**Outputs:**
- `<prefix>_reordered_heatmap.png` — CNV heatmap
- `<prefix>_tumorclones_projection.csv` — barcode-to-clone mapping

---

### 5. `cluster_tumor_umap.R` — UMAP Visualisation

**Purpose:** Generates two UMAP plots from SpaceRanger output: one coloured by tumor/normal annotation and one by graph-based cluster number, with cluster centroids labelled. Compatible with both Visium and Visium HD.

**Usage:**
```bash
Rscript cluster_tumor_umap.R \
  projection.csv \
  clusters.csv \
  annotation.csv \
  output/prefix
```

**Arguments (positional):**

| Position | Description |
|---|---|
| args[1] | UMAP projection CSV (from SpaceRanger: `analysis/umap/gene_expression_2_components/projection.csv`) |
| args[2] | Graph-based cluster CSV (from SpaceRanger: `analysis/clustering/gene_expression_graphclust/clusters.csv`) |
| args[3] | Annotation CSV (columns: `cluster`, `annotate`) |
| args[4] | Output file prefix |

**Outputs:**
- `<prefix>_tumor_anno.png` — UMAP coloured by tumor/normal/other annotation (2000×2000 px)
- `<prefix>_cluster_anno.png` — UMAP coloured by cluster number with centroid labels (2000×2000 px)
- `<prefix>_umapData_annotation.tsv` — full UMAP table with cluster and annotation columns

---

### 6. `ST_RNA_median_armlevel_clones_v2.R` — Arm-Level CNV Averages per Clone (Visium)

**Purpose:** Computes per-clone average CNV profiles from the CDT file, collapses them to chromosomal arm-level medians, and outputs arm-level summary tables. Also processes microdissection region data to produce region-specific weighted averages. Requires a reference centromere position file at `/c4/home/varunachalam/00_reference/chr_centromere_start_end.tsv` — **update this path for your system**.

**Upstream tool:** STmut ([stmut](https://github.com/limin321/stmut))

**Usage:**
```bash
Rscript ST_RNA_median_armlevel_clones_v2.R \
  CNVs_OrganizedByGEcluster_UMIcount.cdt \
  BarcodeLegend.csv \
  cluster_order.txt \
  SampleName \
  output_folder/ \
  microdissection_regions.csv
```

**Arguments (positional):**

| Position | Description |
|---|---|
| args[1] | CDT file from STmut |
| args[2] | Barcode legend CSV |
| args[3] | Cluster order TXT file (no header; two columns: cluster, clone label) |
| args[4] | Sample name (used as output file prefix) |
| args[5] | Output folder path |
| args[6] | Microdissection region CSV (columns: barcode, region) |

**Outputs:**
- `<sample>_tumor_clones_average.tsv` — arm-level CNV medians per clone and combined tumor/normal averages
- `<sample>_microdissected_tumor_clones_average.tsv` — arm-level CNV medians per microdissection region
- `<sample>_normal_clone_proportions.tsv` — proportion of each normal clone
- `<sample>_all_clone_proportions.tsv` — proportion of all clones in tissue
- `<sample>_tumor_clone_proportions.tsv` — clone proportions within tumor microdissection regions

---

### 7. `ST_RNA_median_armlevel_clones_hires_simplfied_v2.R` — Arm-Level CNV Averages per Clone (Visium HD)

**Purpose:** Same as `ST_RNA_median_armlevel_clones_v2.R` but adapted for Visium HD. Uses `main_barcode` / `merged_barcodes` conventions, requires an additional cluster info file, and reads barcode data differently. The same centromere reference path dependency applies.

**Upstream tool:** STmut-hires ([stmut-hires](https://github.com/limin321/stmut-hires))

**Usage:**
```bash
Rscript ST_RNA_median_armlevel_clones_hires_simplfied_v2.R \
  CNVs_OrganizedByGEcluster_UMIcount.cdt \
  BarcodeLegend.csv \
  clusters.csv \
  cluster_order.txt \
  SampleName \
  output_folder/ \
  microdissection_regions.csv
```

**Arguments (positional):**

| Position | Description |
|---|---|
| args[1] | CDT file from STmut-hires |
| args[2] | Barcode legend CSV (uses `main_barcode`, `merged_barcodes` columns) |
| args[3] | Cluster info CSV from Loupe Browser (columns: barcode, Cluster) |
| args[4] | Cluster order TXT file (no header; two columns: cluster, clone label) |
| args[5] | Sample name |
| args[6] | Output folder path |
| args[7] | Microdissection region CSV |

**Outputs:** Same as `ST_RNA_median_armlevel_clones_v2.R`.

---

### 8. `ST_RNA_median_armlevel_clones_aggregate_samples_v2.R` — Arm-Level CNV Averages with Fake Barcodes (Visium, Aggregated)

**Purpose:** Identical to `ST_RNA_median_armlevel_clones_v2.R` but designed for **aggregated samples** where 10x `aggr` pipeline has been used, introducing fake/remapped barcodes. Accepts an additional fake barcode mapping file to correctly link microdissection region barcodes back to real barcodes.

**Upstream tool:** STmut ([stmut](https://github.com/limin321/stmut))

**Usage:**
```bash
Rscript ST_RNA_median_armlevel_clones_aggregate_samples_v2.R \
  CNVs_OrganizedByGEcluster_UMIcount.cdt \
  BarcodeLegend.csv \
  cluster_order.txt \
  SampleName \
  output_folder/ \
  microdissection_regions.csv \
  fake_barcode_mapping.csv
```

**Arguments (positional):**

| Position | Description |
|---|---|
| args[1] | CDT file from STmut |
| args[2] | Barcode legend CSV |
| args[3] | Cluster order TXT file (no header; two columns: cluster, clone label) |
| args[4] | Sample name |
| args[5] | Output folder path |
| args[6] | Microdissection region CSV (columns: barcode, region) |
| args[7] | Fake barcode mapping CSV (columns: Org_barcode, barcode) for `aggr` pipeline remapping |

**Outputs:** Same as `ST_RNA_median_armlevel_clones_v2.R`.

---

### 9. `panelA_rna_dna_combined_template.R` — DNA–RNA Panel Template (Visium)

**Purpose:** Creates a combined chromosome coverage area chart showing the proportion of genes/bins per chromosome in both the RNA (STmut CDT) and DNA (CNVkit `.cnr` or `.cdt`) data. The resulting PDF is used as a figure panel template to visually confirm chromosomal representation across modalities.

**Usage:**
```bash
Rscript panelA_rna_dna_combined_template.R \
  -d sample_DNA.cnr \
  -r CNVs_RankedBySimilarityToDNA.cdt \
  -o output/prefix
```

**Arguments:**

| Flag | Description |
|---|---|
| `-d` / `--dna_cdt` | DNA CNV file: either a CNVkit `.cnr` file or a pre-formatted `.cdt` file |
| `-r` / `--rna_cdt` | RNA CDT file from STmut (`CNVs_RankedBySimilarityToDNA.cdt`) |
| `-o` / `--output` | Output file prefix |

**Outputs:**
- `<prefix>_panelC_rna_dna_combined_template.pdf` — area chart panel (2×10 inches) suitable for figure assembly

**Note:** If a `.cnr` file is supplied for `--dna_cdt`, the script automatically converts it to a `.cdt` file alongside the original.

---

### 10. `panelA_rna_dna_combined_template_hires.R` — DNA–RNA Panel Template (Visium HD)

**Purpose:** Same as `panelA_rna_dna_combined_template.R` but reads the RNA CDT in **Parquet** format (STmut-hires output). Automatically converts the Parquet to a tab-separated CDT file as a side-output.

**Upstream tool:** STmut-hires ([stmut-hires](https://github.com/limin321/stmut-hires))

**Usage:**
```bash
Rscript panelA_rna_dna_combined_template_hires.R \
  -d sample_DNA.cnr \
  -r CNVs_RankedBySimilarityToDNA.parquet \
  -o output/prefix
```

**Arguments:** Same flags as `panelA_rna_dna_combined_template.R`.

**Outputs:**
- `<prefix>_panelC_rna_dna_combined_template.pdf` — combined DNA/RNA chromosome coverage panel
- A converted tab-separated text file from the input Parquet (same path, `.parquet` extension stripped)

---

## Key Input Files

The following files are expected from STmut / STmut-hires and Loupe Browser exports:

| File | Source | Used by |
|---|---|---|
| `cassSumm.tsv` / `cassSumm.parquet` | STmut / STmut-hires | `cassSumm_cat_ROC*` |
| `BarcodeLegend.csv` | STmut / STmut-hires | Most scripts |
| `CNVs_OrganizedByGEcluster_UMIcount.cdt` | STmut / STmut-hires | `reorder_cdt_file*`, `ST_RNA_median_armlevel*` |
| `CNVs_RankedBySimilarityToDNA.cdt` / `.parquet` | STmut / STmut-hires | `panelA_rna_dna_combined_template*` |
| `graph_based_clusters.csv` | Loupe Browser export | `cassSumm_cat_ROC*`, `reorder_cdt_file_hires`, `cluster_tumor_umap` |
| `projection.csv` | SpaceRanger UMAP output | `cluster_tumor_umap` |
| `clusters.csv` | SpaceRanger clustering output | `cluster_tumor_umap`, `ST_RNA_median_armlevel_hires*` |
| `annotation.csv` | User-prepared | All scripts — two columns: `cluster`, `annotate` |
| `cluster_order.txt` | User-prepared | `reorder_cdt_file*`, `ST_RNA_median_armlevel*` |
| `microdissection_regions.csv` | User-prepared (from Loupe Browser) | `ST_RNA_median_armlevel*` |
| `fake_barcode_mapping.csv` | User-prepared (from 10x aggr) | `ST_RNA_median_armlevel_clones_aggregate_samples_v2.R` |
| `sample_DNA.cnr` or `.cdt` | CNVkit DNA CNV output | `panelA_rna_dna_combined_template*` |

### annotation.csv format
```
cluster,annotate
Cluster1,tumor
Cluster2,normal
Cluster3,immune
```

### cluster_order.txt format (no header, tab or space separated)
```
Cluster4	tumor1
Cluster5	tumor2
Cluster1	normal
Cluster2	immune
```

The `annotate` column in annotation files and clone labels in `cluster_order.txt` use specific keywords for pattern matching:
- **Tumor**: any label containing `tumor`
- **Normal/other**: labels matching `immune`, `epithelia`, `other`, `endothelial`, `fibroblast`, `nevus` (case-insensitive)
- **Microdissection regions**: labels matching `Nevus`, `nevus`, `MIS`, `Invasive`, `Metastasis2`, `tumor`, `invasive`, `metastasis`, `DNA`, `meta` (case-insensitive)

---

## Important Notes

1. **Centromere reference file:** Scripts `ST_RNA_median_armlevel_clones_v2.R`, `ST_RNA_median_armlevel_clones_hires_simplfied_v2.R`, and `ST_RNA_median_armlevel_clones_aggregate_samples_v2.R` hardcode the path `/c4/home/varunachalam/00_reference/chr_centromere_start_end.tsv`. **You must update this path** to your system's centromere TSV file before running. The file should have columns: `chromosome`, `cent_start`, `cent_end`.

2. **Visium vs Visium HD:** Scripts without `_hires` in the name are for standard Visium data (spot barcodes, `barcodes` column). Scripts with `_hires` are for Visium HD (bin barcodes, `main_barcode` / `merged_barcodes` columns, Parquet format inputs).

3. **Loupe Browser compatibility:** Output `_cloupe_projection.csv` and `_tumorclones_projection.csv` files are formatted for direct import into 10x Loupe Browser as custom categories.

4. **Automatic package installation:** All scripts will attempt to install any missing CRAN packages automatically. `ComplexHeatmap` and `circlize` from Bioconductor must be installed manually.

---

## Citation

If you use these scripts, please cite the associated STmut / STmut-hires publications and this repository.

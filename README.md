# Gene-Expression-Omnibus (GEO) NCBI Disease-Agnostic Normalization Pipeline (R)

This repository contains an R script that downloads and processes GEO series (GSE) for any disease of interest, performs **platform-aware normalization**, collapses probes to gene-level expression, and exports a single Excel workbook plus a summary plot for a user-defined gene (e.g. `ROR1`).

## Overview

For a user-specified disease keyword set (e.g. marginal zone lymphoma, CLL, AML), the pipeline:

1. Reads a `gds_result_<DISEASE>.txt` file containing GEO search results.
2. Extracts GSE accessions (`GSE####`) from the text file.
3. Downloads the Series Matrix files via `GEOquery` (with caching).
4. Filters samples by:
   - Free-text disease keywords in the sample annotations.
   - Exclusion of obvious **cell lines** / immortalized cell models.
5. Applies **platform-aware normalization**:
   - Detects GPL and manufacturer (Affymetrix, Agilent, Illumina, NanoString, or unknown).
   - Uses `edgeR::calcNormFactors()` + `cpm(log=TRUE)` for count-like matrices.
   - Uses `limma::normalizeBetweenArrays()` (quantile / Aquantile) for microarrays.
   - Uses a simple log2 + median-centering approach for NanoString.
6. Collapses probe-level data to **gene-level** using common annotation columns (e.g. `Gene.symbol`, `SYMBOL`, etc.).
7. Writes per-GSE-block normalized expression and metadata to `.rds` files.
8. Streams all blocks into a single Excel workbook:
   - One sheet per block: all genes × samples (or an optional gene whitelist).
   - One compact summary sheet listing the expression of a **gene of interest** across all samples.
9. Produces a violin/box/jitter plot of the gene-of-interest expression across all disease samples.

The goal is a **reproducible, disease-agnostic GEO pre-processing pipeline** that can be re-used by changing only a small configuration block.

---

## File Structure

For a given disease (e.g. `MZL`), the script assumes/creates the following structure under a base root:

```text
<base_root>/
  └─ <DISEASE>/
       ├─ gds_result_<DISEASE>.txt       # Required input (GEO search results)
       ├─ cache/                         # GEO Series Matrix cache (auto-generated)
       ├─ rds/                           # Per-GSE block RDS files (auto-generated)
       ├─ <DISEASE>_merged.xlsx          # Output Excel workbook
       ├─ <GENE>_expression_<DISEASE>.png # Output gene expression plot
       └─ run_log_<DISEASE>.txt          # Log file
```

Example (Windows):

```text
C:/Users/NAME/Downloads/
  └─ MZL/
       ├─ gds_result_MZL.txt
       ├─ cache/
       ├─ rds/
       ├─ MZL_merged.xlsx
       ├─ ROR1_expression_MZL.png
       └─ run_log_MZL.txt
```

---

## Main Script Configuration

At the top of the R script there is a **user configuration block**. You normally only need to edit these four variables:

```r
# ---- User configuration ----
disease_name     <- "MZL"  # e.g., "MZL", "CLL", "DLBCL", ...
disease_keywords <- c("mzl", "marginal zone", "splenic marginal",
                      "nodal marginal", "malt")
gene_of_interest <- "ROR1" # summary gene to track/plot
base_root        <- "C:/Users/NAME/Downloads"  # parent directory for all diseases
```

- `disease_name`  
  Label used to build folder names and output file names (e.g. `MZL_merged.xlsx`).

- `disease_keywords`  
  Free-text keywords used to identify disease samples based on GEO `title`, `characteristics`, `description`, and related pheno fields. Case-insensitive; any match passes the sample.

- `gene_of_interest`  
  Gene symbol for the summary sheet and plot (e.g. `ROR1`, `MS4A1`, `CD19`, etc.).

- `base_root`  
  Root directory containing per-disease subfolders (e.g. `C:/Users/NAME/Downloads`).

### Optional: Gene Whitelist

To reduce the size of each Excel sheet you can optionally restrict to a small set of genes:

```r
GENE_WHITELIST <- NULL  # keep all genes

# Example:
# GENE_WHITELIST <- c("ROR1", "MS4A1", "CD19", "CD79B", "BTK", "PAX5")
```

When `GENE_WHITELIST` is non-`NULL`, only those genes are retained in the per-block expression matrices.

---

## Dependencies

The script installs missing CRAN and Bioconductor packages automatically (if allowed by permissions). Required packages:

- **CRAN**: `stringr`, `readr`, `dplyr`, `tibble`, `purrr`, `janitor`, `ggplot2`, `tidyr`, `openxlsx`
- **Bioconductor**: `GEOquery`, `Biobase`, `limma`, `edgeR`, `annotate`

On a fresh R installation you may need to approve package installations, or pre-install them manually:

```r
install.packages(c("stringr","readr","dplyr","tibble","purrr",
                   "janitor","ggplot2","tidyr","openxlsx"),
                 repos = "https://cloud.r-project.org")

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org")
}
BiocManager::install(c("GEOquery","Biobase","limma","edgeR","annotate"))
```

---

## Input: `gds_result_<DISEASE>.txt`

You can obtain this file by:
1. Running a GEO search (e.g. via **GEO DataSets** for the disease of interest).
2. Saving the result page text as `gds_result_<DISEASE>.txt`, or copying the table into a text file.

The script only needs the GSE accessions (e.g. `GSE12345`, `GSE67890`) that are present in the file; all other content is ignored.

The function:

```r
extract_gse <- function(txt) unique(str_extract_all(txt, "GSE\\d+") |> unlist())
```

parses all `GSE####` identifiers from the file and uses them as the candidate series to download and process.

---

## Normalization Strategy

For each GSE / platform:

1. **GPL Detection**
   - `detect_gpl()` uses `Meta(eset)$platform_id`, selected pheno columns, or `experimentData@other$platform_id` to infer the GPL.
   - `platform_class()` queries `getGPL()` and classifies the platform into:
     - `Affymetrix`
     - `Agilent_1color`
     - `Agilent_2color`
     - `Illumina`
     - `NanoString`
     - `Unknown`

2. **Counts vs. Microarray Heuristic**
   - `is_counts_like()` checks integer-ish values, dynamic range, and zero fraction to decide whether the matrix is count-like.

3. **Normalization Methods**
   - Count-like data: `edgeR::calcNormFactors()` + `edgeR::cpm(log = TRUE, prior.count = 1)`
   - Affymetrix / Illumina / Agilent 1-color: log2 transform (if needed) + `limma::normalizeBetweenArrays(..., "quantile")`
   - Agilent 2-color: either `Aquantile` or quantile (if data appear log-ratio-like).
   - NanoString: log2 transform + per-sample median-centering.
   - Unknown: log2 transform (if needed) + `normalizeBetweenArrays(..., "quantile")`.

4. **Probe-to-Gene Collapse**
   - `collapse_to_genes()` scans typical gene annotation columns in `fData(eset)` and performs mean (via `rowsum`/`table`) per-gene collapse.

Each processed block is written to `rds/` as:

```r
list(
  expr = <gene x sample matrix>,
  meta = <sample-level phenotype tibble>
)
```

---

## Outputs

After a successful run for a given `disease_name` and `gene_of_interest`, you should see:

- `rds/` directory containing per-GSE-block normalized matrices.
- `<DISEASE>_merged.xlsx`
  - One sheet per block (`<DISEASE>_GSE####_i` truncated to 31 characters).
  - One summary sheet named `<GENE>_<DISEASE>` containing:
    - `Block`, `GSE`, `GSM`, `Gene`, `Value` (normalized expression).
- `<GENE>_expression_<DISEASE>.png`
  - Violin + box + jitter plot of gene expression across all disease samples.
- `run_log_<DISEASE>.txt`
  - Timestamped log messages describing progress, normalization choices, and any skipped series / blocks.

---

## Example Usage

### Example 1: Marginal Zone Lymphoma (MZL)

```r
disease_name     <- "MZL"
disease_keywords <- c("mzl", "marginal zone", "splenic marginal",
                      "nodal marginal", "malt")
gene_of_interest <- "ROR1"
base_root        <- "C:/Users/NAME/Downloads"
```

Place `gds_result_MZL.txt` in `C:/Users/NAME/Downloads/MZL/`, then run the script. Outputs will be written into that folder.

### Example 2: Chronic Lymphocytic Leukemia (CLL)

```r
disease_name     <- "CLL"
disease_keywords <- c("cll", "chronic lymphocytic leukemia",
                      "b-chronic lymphocytic", "b cell cll")
gene_of_interest <- "ROR1"  # or any marker of interest
base_root        <- "C:/Users/NAME/Downloads"
```

Place `gds_result_CLL.txt` into `C:/Users/NAME/Downloads/CLL/` and re-run. The same script will now generate `CLL_merged.xlsx`, `ROR1_expression_CLL.png`, and `run_log_CLL.txt` under the `CLL` folder.

---

## Notes and Limitations

- Phenotype-based disease filtering uses **free-text matching** in GEO annotations and is inherently imperfect; manual review of `run_log_<DISEASE>.txt` and the Excel sheets is recommended.
- Cell line exclusion is heuristic and based on keywords such as `"cell line"`, `"cell-line"`, `"immortalized"` in the pheno text.
- Some platforms may lack robust gene annotation; in that scenario, rownames are treated as gene identifiers and prefixed with `FEATURE_` where necessary.
- Very small series or series with mostly missing / non-finite values may be skipped.
- For complex mixed cohorts (e.g. CLL vs Richter transformation), additional manual stratification downstream of this script is typically required.

---

## Reproducibility

- All major decisions (platform classification, normalization method, number of series processed, skipped series, etc.) are logged in `run_log_<DISEASE>.txt` with timestamps.
- Per-block RDS files allow reconstruction or re-analysis without re-downloading or re-normalizing the entire dataset.
- The script is written to be **disease-agnostic**: you can re-use it across multiple entities by adjusting `disease_name`, `disease_keywords`, and `gene_of_interest` while keeping the core pipeline unchanged.

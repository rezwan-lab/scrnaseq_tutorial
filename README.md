# Single-Cell RNA-seq Analysis Pipeline Tutorial

A comprehensive, sample-independent tutorial for analyzing single-cell RNA sequencing data using Seurat and Harmony integration.
Author: Dr Rezwanuzzaman Laskar, PhD

## Table of Contents

- [Overview](#overview)
- [Prerequisites](#prerequisites)
- [Installation](#installation)
- [Pipeline Steps](#pipeline-steps)
  - [Step 0: Environment Setup](#step-0-environment-setup)
  - [Step 1: Library Loading](#step-1-library-loading)
  - [Step 2: Data Acquisition](#step-2-data-acquisition)
  - [Step 3: Data Loading](#step-3-data-loading)
  - [Step 4: Quality Control](#step-4-quality-control)
  - [Step 5: QC Visualization](#step-5-qc-visualization)
  - [Step 6: Sample Preprocessing](#step-6-sample-preprocessing)
  - [Step 7: Batch Effect Assessment](#step-7-batch-effect-assessment)
  - [Step 8: Harmony Integration](#step-8-harmony-integration)
  - [Step 9: Post-Integration Analysis](#step-9-post-integration-analysis)
  - [Step 10: Integration Quality Assessment](#step-10-integration-quality-assessment)
  - [Step 11: Biological Marker Validation](#step-11-biological-marker-validation)
  - [Step 12: Marker Gene Discovery](#step-12-marker-gene-discovery)
  - [Step 13: Heatmap Visualization](#step-13-heatmap-visualization)
  - [Step 14: Cell Type Annotation](#step-14-cell-type-annotation)
  - [Step 15: Composition Analysis](#step-15-composition-analysis)
  - [Step 16: Results Export](#step-16-results-export)
- [Key Concepts](#key-concepts)
- [Troubleshooting](#troubleshooting)
- [References](#references)

---

## Overview

This pipeline provides a comprehensive workflow for single-cell RNA sequencing (scRNA-seq) analysis, with detailed explanations of each step's biological and technical rationale. The pipeline is sample-independent and can be adapted to any scRNA-seq dataset generated using 10X Genomics technology.

### Key Features

- **Adaptive quality control** using MAD-based thresholds
- **Harmony integration** for batch effect correction
- **Comprehensive documentation** explaining parameters and biological significance
- **Visualization-driven** quality assessment
- **Sample-independent** design for broad applicability

### Workflow Summary

```
Raw Data → QC → Normalization → Integration → Clustering → Annotation → Analysis
```

---

## Prerequisites

### Software Requirements

- R (≥ 4.0.0)
- RStudio (recommended) or Google Colab with R runtime

### R Packages

```r
# Core analysis packages
- Seurat (≥ 5.0.0)
- harmony
- hdf5r

# Data manipulation and visualization
- ggplot2
- dplyr
- patchwork
- cowplot
- viridis
- RColorBrewer
```

### Input Data

- 10X Genomics filtered feature-barcode matrices in HDF5 (.h5) format
- Data can be downloaded from GEO (Gene Expression Omnibus) or other repositories
- Multiple samples for batch integration

---

## Installation

### Step 0: Environment Setup

```r
# Install BiocManager for Bioconductor packages
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Install Seurat
if (!requireNamespace("Seurat", quietly = TRUE)) {
  install.packages("Seurat")
}

# Install Harmony
if (!requireNamespace("harmony", quietly = TRUE)) {
  install.packages("harmony")
}

# Install support packages
packages <- c("ggplot2", "dplyr", "patchwork", "cowplot", "viridis", "RColorBrewer")
for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

# Install HDF5 support
if (!requireNamespace("hdf5r", quietly = TRUE)) {
  install.packages("hdf5r")
}
```

**Rationale**: Single-cell RNA-seq analysis requires specialized packages for data handling, normalization, dimensionality reduction, and visualization. Unlike bulk RNA-seq, scRNA-seq captures gene expression at individual cell resolution, enabling identification of rare cell populations and cellular heterogeneity.

**Package Explanations**:
- **Seurat**: Comprehensive toolkit for scRNA-seq analysis developed by Satija Lab
- **harmony**: Fast batch correction algorithm that preserves biological variation
- **hdf5r**: Interface for HDF5 format commonly used for 10X Genomics data
- **ggplot2**: Advanced visualization library for publication-quality graphics

---

## Pipeline Steps

### Step 1: Library Loading

```r
library(Seurat)
library(harmony)
library(ggplot2)
library(dplyr)
library(patchwork)
library(cowplot)

# Configure memory allocation for large datasets
options(future.globals.maxSize = 8000 * 1024^2)  # 8GB limit

# Set random seed for reproducibility
set.seed(42)

# Print version information
cat("\n=== SOFTWARE ENVIRONMENT ===\n")
cat("Seurat:", as.character(packageVersion("Seurat")), "\n")
cat("harmony:", as.character(packageVersion("harmony")), "\n")
cat("R:", R.version.string, "\n")

# Create output directory
output_dir <- "./results"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}
```

**Why this matters**:
- Proper configuration prevents memory errors and ensures reproducibility
- Recording package versions is essential for troubleshooting and publication
- Memory allocation (future.globals.maxSize): scRNA-seq datasets are large. Setting 8GB limit prevents R from crashing during memory-intensive operations
- Random seed (set.seed): Many algorithms use random number generation (e.g., UMAP, subsampling). Setting seed ensures reproducible results

---

### Step 2: Data Acquisition

```r
cat("\n=== DATA ACQUISITION ===\n")

# Create data directory
data_dir <- "./data"
if (!dir.exists(data_dir)) {
  dir.create(data_dir, recursive = TRUE)
}

# Define sample information
files_info <- list(
  Sample_1 = list(
    gsm = "GSM0000000",  # Replace with actual GSM ID
    filename = "GSM0000000_sample1_filtered_gene_bc_matrices.h5"
  ),
  Sample_2 = list(
    gsm = "GSM0000001",
    filename = "GSM0000001_sample2_filtered_gene_bc_matrices.h5"
  ),
  Sample_3 = list(
    gsm = "GSM0000002",
    filename = "GSM0000002_sample3_filtered_gene_bc_matrices.h5"
  )
  # Add additional samples as needed
)

# Download function
download_geo_file <- function(gsm, filename, data_dir) {
  gsm_prefix <- substr(gsm, 1, 7)
  url <- paste0(
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/",
    gsm_prefix, "nnn/", gsm, "/suppl/", filename
  )
  
  dest_file <- file.path(data_dir, filename)
  
  if (!file.exists(dest_file)) {
    cat("  Downloading:", filename, "\n")
    tryCatch({
      download.file(url, dest_file, mode = "wb", quiet = TRUE)
      cat("    ✓ Download successful\n")
    }, error = function(e) {
      cat("    ✗ Download failed:", e$message, "\n")
    })
  } else {
    cat("  ✓ File already present:", filename, "\n")
  }
  
  return(dest_file)
}

# Execute downloads
file_paths <- list()
for (sample_name in names(files_info)) {
  info <- files_info[[sample_name]]
  file_paths[[sample_name]] <- download_geo_file(
    info$gsm,
    info$filename,
    data_dir
  )
}
```

**Background on data sources**:
- GEO is NCBI's public repository for high-throughput sequencing data
- Datasets are identified by GSE (GEO Series) accession numbers
- Individual samples have GSM (GEO Sample) identifiers

**File format (.h5)**:
- HDF5 (Hierarchical Data Format) efficiently stores large sparse matrices
- 10X Genomics uses this format for filtered feature-barcode matrices
- Contains: gene IDs, cell barcodes, and expression counts

**Filtered vs Raw data**:
- **Filtered**: 10X CellRanger has removed empty droplets (technical artifacts)
- **Raw**: Contains all detected barcodes including empty droplets
- For most analyses, filtered matrices are appropriate starting point

---

### Step 3: Data Loading

```r
cat("\n=== LOADING EXPRESSION MATRICES ===\n")

file_paths_vec <- unlist(file_paths)
sample_names <- names(file_paths_vec)
seurat_list <- list()

for (i in seq_along(file_paths_vec)) {
  sample_name <- sample_names[i]
  file_path <- file_paths_vec[i]
  
  cat("Loading:", sample_name, "\n")
  
  tryCatch({
    # Read 10X HDF5 file
    counts <- Read10X_h5(file_path)
    
    # Create Seurat object
    seurat_obj <- CreateSeuratObject(
      counts = counts,
      project = sample_name,
      min.cells = 3,      # Gene must be in at least 3 cells
      min.features = 200  # Cell must have at least 200 genes
    )
    
    # Add sample metadata
    seurat_obj$sample <- sample_name
    seurat_obj$orig.ident <- sample_name
    
    seurat_list[[sample_name]] <- seurat_obj
    
    cat("  ✓ Loaded:", ncol(seurat_obj), "cells,", nrow(seurat_obj), "genes\n")
    
  }, error = function(e) {
    cat("  ✗ Error loading", sample_name, ":", e$message, "\n")
  })
}

cat("\n=== LOADING SUMMARY ===\n")
cat("Samples successfully loaded:", length(seurat_list), "\n")
cat("Total cells across all samples:", sum(sapply(seurat_list, ncol)), "\n")
```

**Seurat object structure**:
Seurat objects are S4 class containers that organize:
- Count matrices (raw and normalized)
- Cell metadata (QC metrics, cluster assignments, annotations)
- Gene metadata (variable features, marker genes)
- Dimensionality reductions (PCA, UMAP, tSNE)

**Initial filtering parameters**:

**min.cells = 3**:
- Genes detected in fewer than 3 cells are excluded
- Rationale: Genes expressed in very few cells may represent technical noise rather than biological signal
- However, this also risks removing rare but important cell-type markers
- Conservative threshold of 3 cells is standard

**min.features = 200**:
- Cells with fewer than 200 detected genes are excluded
- Rationale: Low gene detection often indicates:
  - Empty droplets (no cell present)
  - Dead/dying cells with degraded RNA
  - Technical issues during library preparation
- Setting at 200 is conservative; more stringent QC follows in next step

---

### Step 4: Quality Control

```r
cat("\n=== QUALITY CONTROL ASSESSMENT ===\n")

perform_qc <- function(seurat_obj, sample_name) {
  
  cat("\nProcessing:", sample_name, "\n")
  cat("  Initial cell count:", ncol(seurat_obj), "\n")
  
  # Calculate QC metrics
  # Mitochondrial percentage
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
    seurat_obj,
    pattern = "^mt-"  # Mouse: "^mt-", Human: "^MT-"
  )
  
  # Ribosomal percentage
  seurat_obj[["percent.ribo"]] <- PercentageFeatureSet(
    seurat_obj,
    pattern = "^Rp[sl]"
  )
  
  # Hemoglobin contamination
  seurat_obj[["percent.hb"]] <- PercentageFeatureSet(
    seurat_obj,
    pattern = "^Hb[^(p)]"
  )
  
  # Complexity score
  seurat_obj[["log10GenesPerUMI"]] <- log10(seurat_obj$nFeature_RNA) /
                                       log10(seurat_obj$nCount_RNA)
  
  # Adaptive threshold calculation using MAD
  nFeature_median <- median(seurat_obj$nFeature_RNA)
  nFeature_mad <- mad(seurat_obj$nFeature_RNA)
  
  nCount_median <- median(seurat_obj$nCount_RNA)
  nCount_mad <- mad(seurat_obj$nCount_RNA)
  
  n_mad <- 2.5
  
  min_features <- max(200, nFeature_median - n_mad * nFeature_mad)
  max_features <- nFeature_median + n_mad * nFeature_mad
  
  min_counts <- max(500, nCount_median - n_mad * nCount_mad)
  max_counts <- nCount_median + n_mad * nCount_mad
  
  max_mito <- 10  # Adjust based on tissue type
  
  cat("  Calculated thresholds:\n")
  cat("    Gene count range:", round(min_features), "-", round(max_features), "\n")
  cat("    UMI count range:", round(min_counts), "-", round(max_counts), "\n")
  cat("    Maximum mitochondrial %:", max_mito, "\n")
  
  # Apply filters
  cells_before <- ncol(seurat_obj)
  
  seurat_obj <- subset(
    seurat_obj,
    subset = nFeature_RNA >= min_features &
             nFeature_RNA <= max_features &
             nCount_RNA >= min_counts &
             nCount_RNA <= max_counts &
             percent.mt <= max_mito
  )
  
  cells_after <- ncol(seurat_obj)
  cells_removed <- cells_before - cells_after
  pct_removed <- round(100 * cells_removed / cells_before, 1)
  
  cat("  Post-QC cell count:", cells_after,
      "(removed", cells_removed, "=", pct_removed, "%)\\n")
  
  return(seurat_obj)
}

# Apply QC to each sample
seurat_list_qc <- list()
for (sample_name in names(seurat_list)) {
  seurat_list_qc[[sample_name]] <- perform_qc(
    seurat_list[[sample_name]],
    sample_name
  )
}

seurat_list <- seurat_list_qc
rm(seurat_list_qc)
```

**Critical principle**: QC MUST be performed BEFORE integration, never after.

**Key QC metrics explained**:

#### 1. Mitochondrial percentage (percent.mt)

**Why it matters**: High mitochondrial content indicates:
- Damaged cell membranes (cytoplasmic RNA leaked out)
- Dead/dying cells (apoptotic cells show elevated mt-RNA)
- Stress responses (cellular stress increases mitochondrial activity)

**Threshold consideration**:
- Varies by tissue type (metabolically active tissues naturally higher)
- Typically 5-10% for most mammalian tissues
- Up to 20% acceptable for highly metabolic tissues (heart, liver)

**Species-specific patterns**:
- Mouse: mt- genes (lowercase)
- Human: MT- genes (uppercase)

#### 2. Ribosomal percentage (percent.ribo)

**Interpretation**: High ribosomal content indicates:
- Actively translating cells (normal)
- Potential stress response

Pattern recognition: Rp[sl] for mouse, RP[SL] for human

#### 3. Hemoglobin percentage (percent.hb)

**Significance**: Elevated in:
- Blood contamination (common in tissue dissociation)
- Incomplete perfusion during tissue harvest
- Present in vascularized tissues

#### 4. nFeature_RNA (genes detected per cell)

- **Too low**: Empty droplets, dead cells, technical failures
- **Too high**: Doublets (two cells in one droplet) or multiplets

**Doublet explanation**: 10X microfluidics occasionally captures 2+ cells per droplet. Doublets artificially show:
- ~2× the gene count
- Mixed cell-type signatures
- Confound clustering and differential expression

#### 5. nCount_RNA (total UMI per cell)

Reflects: Library size, cell size, capture efficiency. Correlation with nFeature is expected and normal.

#### 6. log10GenesPerUMI (complexity score)

**Measures**: Transcript diversity relative to total counts
- Low values suggest: RNA degradation or technical artifacts
- Expected: ~0.8-0.9 for healthy cells

### Adaptive thresholding with MAD (Median Absolute Deviation)

**Why use MAD instead of fixed cutoffs?**
- Different samples have different quality distributions
- Developmental stages may naturally vary in gene expression
- Tissue types differ in cell sizes and transcriptional activity
- Fixed thresholds risk removing biological variation or retaining noise

**MAD method**:
1. Calculate median of metric
2. Calculate median absolute deviation from median
3. Set threshold at median ± (n × MAD)
4. Common n values: 2-3 (stricter) to 3-5 (more lenient)

This approach:
- Adapts to each sample's distribution
- Robust to outliers
- Maintains statistical rigor
- Preserves rare cell types

**Expected cell removal**:
- 5-15%: Good quality data
- 15-30%: Moderate quality, acceptable
- >30%: Poor quality, investigate technical issues

---

### Step 5: QC Visualization

```r
cat("\n=== GENERATING QC VISUALIZATIONS ===\n")

# Temporarily merge for visualization
combined_temp <- merge(
  seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list),
  project = "QC_Assessment"
)

# Violin plots
p_qc <- VlnPlot(
  combined_temp,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"),
  group.by = "sample",
  pt.size = 0,
  ncol = 2
) &
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  file.path(output_dir, "01_QC_violins_post_filtering.png"),
  p_qc,
  width = 12, height = 10, dpi = 150
)

# Scatter plots
p_scatter1 <- ggplot(combined_temp@meta.data,
                     aes(x = nCount_RNA, y = nFeature_RNA, color = percent.mt)) +
  geom_point(size = 0.5, alpha = 0.5) +
  scale_color_viridis_c(option = "plasma") +
  facet_wrap(~sample, scales = "free") +
  theme_bw() +
  labs(title = "Gene-UMI Relationship (Color = Mitochondrial %)")

ggsave(
  file.path(output_dir, "02_QC_scatter_gene_umi.png"),
  p_scatter1,
  width = 14, height = 10, dpi = 150
)

# Cell counts bar plot
cell_counts <- data.frame(
  sample = names(seurat_list),
  cells = sapply(seurat_list, ncol)
)

p_cells <- ggplot(cell_counts, aes(x = sample, y = cells, fill = sample)) +
  geom_bar(stat = "identity") +
  geom_text(aes(label = cells), vjust = -0.5) +
  theme_bw() +
  theme(legend.position = "none") +
  labs(title = "High-Quality Cell Count Per Sample")

ggsave(
  file.path(output_dir, "03_cell_counts_per_sample.png"),
  p_cells,
  width = 8, height = 6, dpi = 150
)

rm(combined_temp)
```

**Why visualization is essential**:

Quantitative metrics alone don't reveal:
- Distribution shapes (bimodal, skewed)
- Sample-to-sample variations
- Relationships between QC metrics
- Effectiveness of filtering thresholds

**Violin plots**: Show full distribution of QC metrics
- Width = density of cells at that value
- Reveals multimodal distributions (potential subpopulations)
- Identifies outliers
- Enables sample comparison

**Scatter plots**: Reveal correlations between metrics
- nCount vs nFeature: Expected positive correlation
- Strong linear relationship = healthy cells
- Outliers may be doublets or technical artifacts
- Color by percent.mt identifies damaged cells

**What to look for in QC plots**:
1. Similar distributions across samples (consistent quality)
2. Narrow mitochondrial percentage distributions
3. Strong nCount-nFeature correlation
4. Absence of extreme outliers

---

### Step 6: Sample Preprocessing

```r
cat("\n=== SAMPLE PREPROCESSING ===\n")

preprocess_sample <- function(seurat_obj, sample_name) {
  
  cat("Processing:", sample_name, "\n")
  
  # Normalization
  seurat_obj <- NormalizeData(
    seurat_obj,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  
  # Find Variable Features
  seurat_obj <- FindVariableFeatures(
    seurat_obj,
    selection.method = "vst",
    nfeatures = 2000,
    verbose = FALSE
  )
  
  # Scale Data
  seurat_obj <- ScaleData(
    seurat_obj,
    features = VariableFeatures(seurat_obj),
    vars.to.regress = "percent.mt",
    verbose = FALSE
  )
  
  # Run PCA
  seurat_obj <- RunPCA(
    seurat_obj,
    features = VariableFeatures(seurat_obj),
    npcs = 50,
    verbose = FALSE
  )
  
  cat("  ✓ Preprocessing complete\n")
  return(seurat_obj)
}

# Apply to each sample
for (sample_name in names(seurat_list)) {
  seurat_list[[sample_name]] <- preprocess_sample(
    seurat_list[[sample_name]],
    sample_name
  )
}
```

**Why these steps are necessary**:

#### 1. NORMALIZATION

**Problem**: Different cells have different sequencing depths (total UMI counts). Technical variation in library size confounds biological comparisons.

**Solution**: LogNormalize method
- Formula: log1p((counts / total_counts) × scale_factor)
- Steps:
  1. Divide each gene's count by cell's total counts (accounts for library size)
  2. Multiply by scale factor (10,000) for interpretability
  3. Natural log transformation (log1p = log(x + 1) to handle zeros)

**Result**: Normalized expression comparable across cells

#### 2. VARIABLE FEATURE SELECTION

**Problem**: ~20,000+ genes measured, but most are housekeeping or lowly expressed. Including all genes:
- Increases computational burden
- Adds noise from non-informative genes
- Dilutes biological signal

**Solution**: Identify highly variable genes (HVGs)

**VST (Variance Stabilizing Transformation) method**:
- Identifies genes with high biological variability
- Accounts for mean-variance relationship in scRNA-seq
- Selects genes varying more than expected from technical noise

**nfeatures = 2000**: Standard parameter balancing computational efficiency and biological information retention

**What are HVGs?** Genes showing cell-to-cell variation exceeding technical noise. Examples: Cell-type markers, developmental regulators, signaling molecules

#### 3. SCALING

**Problem**: Different genes have different expression ranges. High-expressing genes would dominate PCA if unscaled.

**Solution**: Z-score normalization
- Formula: (x - mean) / standard_deviation
- For each gene across cells:
  - Center: Subtract mean expression (mean = 0)
  - Scale: Divide by standard deviation (SD = 1)

**Result**: All genes contribute equally to PCA regardless of expression level

**Regression of confounders (vars.to.regress = "percent.mt")**:
- Removes correlation with mitochondrial percentage
- Preserves biological variation of interest
- Optional regressors: Cell cycle scores, batch variables

#### 4. PCA (Principal Component Analysis)

**Purpose**: Dimensionality reduction from ~2000 genes to ~50 PCs

**What PCA does**:
- Identifies directions of maximum variance in gene expression space
- Creates orthogonal axes (PCs) capturing major variation patterns
- Orders PCs by amount of variance explained

**Why reduce dimensions?**
- High-dimensional data is sparse (curse of dimensionality)
- Reduces noise from uninformative genes
- Speeds downstream computations
- Reveals major axes of cellular variation

**Interpretation of PCs**:
- PC1: Often captures main biological differences (e.g., cell types)
- PC2-10: Additional biological variation or batch effects
- Later PCs: May represent noise or subtle variation

**npcs = 50**: Compute 50 PCs initially
- More than will be used (typically use 20-30)
- Allows flexibility in downstream selection

---

### Step 7: Batch Effect Assessment

```r
cat("\n=== PRE-INTEGRATION BATCH EFFECT ASSESSMENT ===\n")

# Merge without integration
combined_unintegrated <- merge(
  seurat_list[[1]],
  y = seurat_list[-1],
  add.cell.ids = names(seurat_list),
  project = "Pre_Integration_Assessment"
)

combined_unintegrated$sample <- sub("_.*", "", colnames(combined_unintegrated))

# Process merged data
combined_unintegrated <- NormalizeData(combined_unintegrated, verbose = FALSE)
combined_unintegrated <- FindVariableFeatures(combined_unintegrated, verbose = FALSE)
combined_unintegrated <- ScaleData(combined_unintegrated, verbose = FALSE)
combined_unintegrated <- RunPCA(combined_unintegrated, npcs = 50, verbose = FALSE)

# Run UMAP
combined_unintegrated <- RunUMAP(
  combined_unintegrated,
  reduction = "pca",
  dims = 1:30,
  verbose = FALSE
)

# Visualize
p_before <- DimPlot(
  combined_unintegrated,
  reduction = "umap",
  group.by = "sample",
  shuffle = TRUE,
  pt.size = 0.3
) +
  ggtitle("BEFORE Integration: Colored by Sample Identity")

ggsave(
  file.path(output_dir, "04_UMAP_before_integration.png"),
  p_before,
  width = 10, height = 8, dpi = 150
)
```

**What are batch effects?**

Technical variation arising from:
- Different sequencing runs
- Different library preparation dates
- Different operators/batches of reagents
- Different 10X chip lanes
- Sample processing time differences

**Batch effects vs biological variation**:

Batch effects:
- Cells cluster by technical variable (sample ID, date)
- Same cell types from different batches appear separate
- Non-biological systematic differences

Biological variation:
- Cells cluster by cell type regardless of batch
- Developmental trajectories span batches
- True heterogeneity within populations

**UMAP visualization**:

UMAP (Uniform Manifold Approximation and Projection):
- Non-linear dimensionality reduction method
- Preserves both local and global structure
- Superior to t-SNE for runtime, global structure, reproducibility

**What to look for**:

Strong batch effect indicators:
- Clear separation by sample with no overlap
- Similar cell types in different regions
- Sample-specific clusters

Minimal batch effect indicators:
- Mixed sample representation in clusters
- Cell type markers drive separation
- Samples overlay in expression space

---

### Step 8: Harmony Integration

```r
cat("\n=== HARMONY INTEGRATION ===\n")

combined <- combined_unintegrated
rm(combined_unintegrated)

# PC Selection Analysis
cat("\n--- Determining Optimal Principal Components ---\n")

# Elbow plot
p_elbow <- ElbowPlot(combined, ndims = 50) +
  geom_vline(xintercept = 25, linetype = "dashed", color = "red") +
  ggtitle("Variance Explained by Principal Components")

ggsave(
  file.path(output_dir, "05_elbow_plot_PC_selection.png"),
  p_elbow,
  width = 8, height = 6, dpi = 150
)

# Quantitative analysis
pct_variance <- combined@reductions$pca@stdev^2 / sum(combined@reductions$pca@stdev^2)
cum_variance <- cumsum(pct_variance)

pc_90 <- min(which(cum_variance >= 0.90))
marginal_gain <- diff(c(0, cum_variance))
pc_elbow <- min(which(marginal_gain < 0.001))
n_pcs_estimate <- min(max(min(pc_90, pc_elbow), 15), 40)

cat("\nPC dimension selection analysis:\n")
cat("  PCs for 90% variance:", pc_90, "\n")
cat("  Elbow point at PC:", pc_elbow, "\n")
cat("  Estimated optimal PCs:", n_pcs_estimate, "\n")

n_pcs_use <- 25

cat("\nUsing", n_pcs_use, "principal components for integration\n")
cat("This captures", round(cum_variance[n_pcs_use] * 100, 1), "% of total variance\n")

# Run Harmony
cat("\n--- Running Harmony Integration ---\n")

combined <- RunHarmony(
  combined,
  group.by.vars = "sample",
  reduction = "pca",
  dims.use = 1:n_pcs_use,
  assay.use = "RNA",
  reduction.save = "harmony",
  plot_convergence = FALSE,
  max.iter.harmony = 20,
  verbose = TRUE
)

# Seurat v5 compatibility
if (packageVersion("Seurat") >= "5.0.0") {
  combined <- JoinLayers(combined)
}
```

**Why Harmony?**

Harmony advantages:
1. **Speed**: Fastest integration algorithm for large datasets
2. **Preservation**: Ideal for developmental time courses and trajectories
3. **Simplicity**: Fewer parameters to tune
4. **Multiple batches**: Can correct for multiple factors simultaneously

**How Harmony works**:
1. Starts with PCA from each sample
2. Iteratively:
   - Assigns cells to clusters
   - Calculates batch-specific corrections
   - Adjusts PC coordinates
3. Converges when corrections stabilize
4. Returns corrected "harmony" embedding

**PC dimension selection**:

Too few PCs (10-15):
- Loss of biological variation
- Over-integration (cell types merge)
- Rare populations lost

Too many PCs (40-50):
- Inclusion of noise
- Computational overhead
- Potential under-integration

Optimal range: 20-30 PCs

**Methods for PC selection**:
1. **Elbow plot**: Visual inspection where curve flattens
2. **Cumulative variance**: PCs explaining 80-90% total variance
3. **Marginal variance**: Select PCs contributing >0.1% additional variance

---

### Step 9: Post-Integration Analysis

```r
cat("\n=== POST-INTEGRATION UMAP AND CLUSTERING ===\n")

# Run UMAP on Harmony embeddings
combined <- RunUMAP(
  combined,
  reduction = "harmony",  # Use Harmony, not PCA!
  dims = 1:n_pcs_use,
  n.neighbors = 30,
  min.dist = 0.3,
  spread = 1,
  verbose = FALSE
)

# Find neighbors and clusters
combined <- FindNeighbors(
  combined,
  reduction = "harmony",
  dims = 1:n_pcs_use,
  verbose = FALSE
)

# Try multiple resolutions
resolutions <- c(0.3, 0.5, 0.8, 1.0)

for (res in resolutions) {
  combined <- FindClusters(
    combined,
    resolution = res,
    verbose = FALSE
  )
  combined[[paste0("clusters_res", res)]] <- combined$seurat_clusters
}

# Use resolution 0.5 as default
combined$seurat_clusters <- combined$clusters_res0.5

n_clusters <- length(unique(combined$seurat_clusters))
cat("✓ Clustering complete:", n_clusters, "clusters at resolution 0.5\n")
```

**UMAP parameters**:
- **n.neighbors (30)**: Local neighborhood size - balances local vs global structure
- **min.dist (0.3)**: Minimum spacing between points in embedding
- **spread (1)**: Scale of embedding

**Clustering resolution**:
- Lower values (0.3): Fewer, broader clusters
- Higher values (1.0): More, finer clusters
- Optimal resolution depends on biological question and dataset complexity

---

### Step 10: Integration Quality Assessment

```r
cat("\n=== INTEGRATION QUALITY CHECK ===\n")

# UMAP by sample
p_sample <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "sample",
  shuffle = TRUE,
  pt.size = 0.3
) +
  ggtitle("AFTER Integration - Colored by Sample")

# UMAP by cluster
p_cluster <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE,
  label.size = 4,
  pt.size = 0.3
) +
  ggtitle("AFTER Integration - Colored by Cluster")

# Split by sample
p_split <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "seurat_clusters",
  split.by = "sample",
  label = TRUE,
  pt.size = 0.2,
  ncol = 3
) +
  ggtitle("Clusters Split by Sample")

# Combine plots
p_integration <- (p_sample | p_cluster) / p_split +
  plot_layout(heights = c(1, 1.5))

ggsave(
  file.path(output_dir, "06_integration_assessment.png"),
  p_integration,
  width = 16, height = 14, dpi = 150
)

# Quantitative metrics
sample_cluster_table <- table(combined$sample, combined$seurat_clusters)

mixing_scores <- apply(sample_cluster_table, 2, function(x) {
  p <- x / sum(x)
  p <- p[p > 0]
  -sum(p * log(p)) / log(length(p))
})

mean_mixing <- mean(mixing_scores, na.rm = TRUE)

cat("\nOverall mixing score:", round(mean_mixing, 3), "\n")
if (mean_mixing > 0.7) {
  cat("✓ GOOD integration - samples are well mixed!\n")
} else if (mean_mixing > 0.5) {
  cat("⚠ MODERATE integration\n")
} else {
  cat("✗ POOR integration\n")
}
```

**Good integration shows**:
- Samples mixed in clusters
- Cell types cluster together regardless of batch
- Preserved biological heterogeneity

**Mixing score interpretation**:
- 1.0 = Perfect mixing
- 0.7-1.0 = Good integration
- 0.5-0.7 = Moderate integration
- <0.5 = Poor integration

---

### Step 11: Biological Marker Validation

```r
cat("\n=== BIOLOGICAL MARKER CHECK ===\n")

# Define cell type markers (adjust for your tissue)
markers <- list(
  CellType1 = c("Gene1", "Gene2", "Gene3"),
  CellType2 = c("Gene4", "Gene5", "Gene6"),
  CellType3 = c("Gene7", "Gene8", "Gene9")
)

# Check which markers are in data
available_markers <- list()
for (celltype in names(markers)) {
  genes <- markers[[celltype]]
  in_data <- genes[genes %in% rownames(combined)]
  if (length(in_data) > 0) {
    available_markers[[celltype]] <- in_data
  }
}

# Score cells for each cell type
for (celltype in names(available_markers)) {
  genes <- available_markers[[celltype]]
  if (length(genes) >= 2) {
    combined <- AddModuleScore(
      combined,
      features = list(genes),
      name = paste0(celltype, "_score"),
      seed = 42
    )
  }
}

# Plot key markers
key_markers <- c("Marker1", "Marker2", "Marker3", "Marker4")
key_markers <- key_markers[key_markers %in% rownames(combined)]

if (length(key_markers) > 0) {
  p_markers <- FeaturePlot(
    combined,
    features = key_markers,
    order = TRUE,
    pt.size = 0.2,
    ncol = 3
  ) & scale_color_viridis_c()
  
  ggsave(
    file.path(output_dir, "07_marker_genes.png"),
    p_markers,
    width = 12, height = 8, dpi = 150
  )
}

# Dot plot
all_markers <- unlist(available_markers)
if (length(all_markers) > 5) {
  p_dotplot <- DotPlot(
    combined,
    features = all_markers,
    group.by = "seurat_clusters"
  ) +
    coord_flip() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(
    file.path(output_dir, "08_marker_dotplot.png"),
    p_dotplot,
    width = 10, height = 12, dpi = 150
  )
}
```

**Marker gene validation**:
- Confirms biological relevance of clusters
- Identifies cell types
- Assesses integration quality
- Guides annotation

**Module scoring**:
- Calculates average expression of gene sets
- Useful for cell type identification
- Robust to individual gene dropout

---

### Step 12: Marker Gene Discovery

```r
cat("\n=== FINDING CLUSTER MARKERS ===\n")

# Find markers for all clusters
all_markers <- FindAllMarkers(
  combined,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.5,
  test.use = "wilcox",
  verbose = TRUE
)

# Filter significant markers
sig_markers <- all_markers %>%
  filter(p_val_adj < 0.05) %>%
  arrange(cluster, desc(avg_log2FC))

# Top 10 per cluster
top10_markers <- sig_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10) %>%
  ungroup()

# Save results
write.csv(
  sig_markers,
  file.path(output_dir, "cluster_markers_all.csv"),
  row.names = FALSE
)

write.csv(
  top10_markers,
  file.path(output_dir, "cluster_markers_top10.csv"),
  row.names = FALSE
)
```

**FindAllMarkers parameters**:
- **only.pos**: Only positive markers (enriched in cluster)
- **min.pct**: Gene must be detected in ≥25% of cells in either group
- **logfc.threshold**: Minimum log2 fold-change (0.5 = 1.4× difference)
- **test.use**: Statistical test ("wilcox" = Wilcoxon rank-sum test)

**Wilcoxon test**:
- Non-parametric test
- Doesn't assume normal distribution
- Appropriate for zero-inflated scRNA-seq data
- Ranks expression values

**Multiple testing correction**:
- p_val_adj: Bonferroni-corrected p-value
- Accounts for testing thousands of genes
- Controls family-wise error rate

---

### Step 13: Heatmap Visualization

```r
cat("\n=== GENERATING HEATMAP ===\n")

top5_markers <- sig_markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5) %>%
  ungroup()

p_heatmap <- DoHeatmap(
  combined,
  features = top5_markers$gene,
  group.by = "seurat_clusters",
  size = 3
) +
  theme(axis.text.y = element_text(size = 6))

ggsave(
  file.path(output_dir, "09_marker_heatmap.png"),
  p_heatmap,
  width = 14, height = 12, dpi = 150
)
```

**Heatmap interpretation**:
- Rows = genes, Columns = cells
- Color = scaled expression (z-score)
- Grouped by cluster
- Reveals cluster-defining genes
- Identifies related clusters

---

### Step 14: Cell Type Annotation

```r
cat("\n=== CELL TYPE ANNOTATION ===\n")

# Manual annotation based on marker inspection
# Review marker plots and assign identities

# Example annotation
cluster_annotations <- c(
  "0" = "CellType_A",
  "1" = "CellType_B",
  "2" = "CellType_C"
  # Continue for all clusters
)

combined$cell_type <- cluster_annotations[as.character(combined$seurat_clusters)]

# Save annotated object
saveRDS(combined, file.path(output_dir, "combined_annotated.rds"))
```

**Annotation strategies**:
1. **Manual**: Based on marker gene expression
2. **Reference-based**: Using SingleR, Azimuth
3. **Transfer learning**: From published datasets
4. **Hybrid**: Combination of methods

---

### Step 15: Composition Analysis

```r
cat("\n=== SAMPLE COMPOSITION ANALYSIS ===\n")

composition <- combined@meta.data %>%
  group_by(sample, seurat_clusters) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(sample) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

p_composition <- ggplot(composition,
                        aes(x = sample, y = proportion, fill = seurat_clusters)) +
  geom_bar(stat = "identity") +
  scale_fill_brewer(palette = "Set3") +
  theme_bw() +
  labs(title = "Cluster Composition by Sample")

ggsave(
  file.path(output_dir, "11_cluster_composition.png"),
  p_composition,
  width = 10, height = 6, dpi = 150
)
```

**Composition analysis reveals**:
- Cell type abundance differences
- Developmental changes
- Treatment effects
- Disease signatures

---

### Step 16: Results Export

```r
cat("\n=== SAVING FINAL RESULTS ===\n")

# Save Seurat object
saveRDS(combined, file.path(output_dir, "final_integrated_object.rds"))

# Save metadata
write.csv(
  combined@meta.data,
  file.path(output_dir, "cell_metadata.csv"),
  row.names = TRUE
)

# Save UMAP coordinates
umap_coords <- as.data.frame(Embeddings(combined, reduction = "umap"))
umap_coords$cell <- rownames(umap_coords)
umap_coords <- merge(umap_coords, combined@meta.data, by.x = "cell", by.y = "row.names")

write.csv(
  umap_coords,
  file.path(output_dir, "umap_coordinates.csv"),
  row.names = FALSE
)

cat("\n=== ANALYSIS COMPLETE ===\n")
cat("Total cells:", ncol(combined), "\n")
cat("Total genes:", nrow(combined), "\n")
cat("Samples:", length(unique(combined$sample)), "\n")
cat("Clusters:", length(unique(combined$seurat_clusters)), "\n")
```

---

## Key Concepts

### 1. Quality Control
- Remove low-quality cells before analysis
- Use adaptive thresholds (MAD method)
- Consider tissue-specific characteristics
- Visualize before and after filtering

### 2. Normalization
- Accounts for sequencing depth differences
- LogNormalize is standard method
- Alternative: SCTransform for complex datasets

### 3. Variable Features
- Focus on biologically informative genes
- Reduces noise and computation
- Typically 2000-3000 features

### 4. Dimensionality Reduction
- PCA: Linear reduction, interpretable
- UMAP: Non-linear, preserves structure
- PC selection critical for integration

### 5. Integration
- Removes technical batch effects
- Preserves biological variation
- Harmony ideal for time-series/developmental data

### 6. Clustering
- Groups similar cells
- Resolution parameter controls granularity
- Validate with marker genes

### 7. Marker Discovery
- Identifies cluster-defining genes
- Statistical testing with FDR correction
- Biological validation essential

### 8. Cell Type Annotation
- Combine automated and manual approaches
- Use known markers
- Consult literature and databases

---

## Troubleshooting

### Poor Integration
**Symptoms**: Samples remain separated after Harmony
**Solutions**:
- Increase number of PCs used
- Check if batch effects are severe
- Consider different integration method
- Ensure QC was performed correctly

### Over-integration
**Symptoms**: Distinct cell types merge together
**Solutions**:
- Reduce number of PCs
- Decrease Harmony iterations
- Verify marker genes are preserved

### Memory Errors
**Solutions**:
- Increase `future.globals.maxSize`
- Process fewer PCs
- Use high-performance computing cluster
- Downsample large datasets

### Too Many/Few Clusters
**Solutions**:
- Adjust clustering resolution
- Try multiple resolutions
- Validate with biological markers
- Consider dataset complexity

### Missing Markers
**Solutions**:
- Check gene nomenclature (mouse vs human)
- Verify genes passed initial filtering
- Use alternative markers
- Check if genes are expressed in dataset

---

## References

### Methods Papers

1. **Seurat**: Hao et al. (2021) "Integrated analysis of multimodal single-cell data" Cell
2. **Harmony**: Korsunsky et al. (2019) "Fast, sensitive and accurate integration" Nature Methods
3. **UMAP**: McInnes et al. (2018) "UMAP: Uniform Manifold Approximation and Projection"

### Best Practices

1. Luecken & Theis (2019) "Current best practices in single-cell RNA-seq" Molecular Systems Biology
2. Amezquita et al. (2020) "Orchestrating single-cell analysis with Bioconductor" Nature Methods

### Resources

- Seurat tutorials: https://satijalab.org/seurat/
- Harmony documentation: https://portals.broadinstitute.org/harmony/
- scRNA-seq best practices: https://www.sc-best-practices.org/

---

## Citation

If you use this pipeline, please cite the relevant tools:

```
# Seurat
Hao, Y., Hao, S., Andersen-Nissen, E. et al. Integrated analysis of multimodal 
single-cell data. Cell 184, 3573–3587.e29 (2021).

# Harmony
Korsunsky, I., Millard, N., Fan, J. et al. Fast, sensitive and accurate integration 
of single-cell data with Harmony. Nat Methods 16, 1289–1296 (2019).
```

---

## License

This tutorial is provided for educational purposes. Please refer to individual software licenses for specific tools used in the pipeline.

---

## Contact

For questions or issues with this tutorial, please open an issue on the GitHub repository.

---

**Last Updated**: January 2026
**Pipeline Version**: 1.0
**Seurat Version**: 5.4.0
**Harmony Version**: 1.2.4

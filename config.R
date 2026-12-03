# config.R - Global settings shared across all analysis notebooks


# ---- Project -----------------------------------------------------------------

project_specifier <- "TCGA-PRAD"
random_seed       <- 1019


# ---- Packages ----------------------------------------------------------------

# Project dependencies (installed in 01_data_preparation.Rmd, loaded in 02+)
required_packages <- c(
  "TCGAbiolinks", "SummarizedExperiment", "dplyr", "tibble",
  "DESeq2", "ggplot2", "igraph", "clusterProfiler",
  "org.Hs.eg.db", "SNFtool", "survival", "survminer"
)

# Verify package installation and attach namespaces (used in notebooks 02+)
check_and_load_packages <- function(packages) {
  missing_packages <- packages[!sapply(packages, requireNamespace, quietly = TRUE)]
  if (length(missing_packages) > 0) {
    stop(
      "Missing packages: ", paste(missing_packages, collapse = ", "),
      " -> run the packages chunk of 01_data_preparation.Rmd first"
    )
  }
  invisible(lapply(packages, library, character.only = TRUE))
}


# ---- Folders and file paths --------------------------------------------------

# Notebooks reside in the project root (working directory during knitting)
root_dir            <- getwd()
data_dir            <- file.path(root_dir, "data")               # cached R objects (git-ignored)
target_download_dir <- file.path(data_dir, "GDCdata")            # raw GDC files
results_dir         <- file.path(root_dir, "results")            # summary CSV tables
image_dir           <- file.path(root_dir, "images")             # vector PDF figures

# Standardized path builders prefixed with project_specifier
data_path    <- function(name) file.path(data_dir, paste0(project_specifier, "_", name))
results_path <- function(name) file.path(results_dir, paste0(project_specifier, "_", name))
image_path   <- function(name) file.path(image_dir, paste0(project_specifier, "_", name))


# ---- Caches ------------------------------------------------------------------

dds_cache   <- data_path("dds.rds")   # cached DESeq2 fit (Task 2)
force_deseq <- FALSE                  # TRUE -> recompute even if cache exists


# ---- Analysis parameters -----------------------------------------------------

# Task 2: differential expression thresholds
padj_thresh <- 0.01                   # Benjamini-Hochberg adjusted p-value (FDR)
lfc_thresh  <- log2(4)                # |log2 fold change| cutoff (4-fold change)

# Task 3: co-expression network parameters
cor_method    <- "spearman"           # "pearson" or "spearman"
cor_threshold <- 0.5                  # hard threshold on |rho|
hub_fraction  <- 0.05                 # hubs = top 5% of connected nodes by degree

# Task 4: differential co-expression network
z_threshold <- 3


# ---- Color palettes ----------------------------------------------------------

# General palette
color_palette <- c(
  primary   = "orange",
  secondary = "navy",
  tertiary  = "tomato",
  neutral   = "grey"
)

# Tissue condition
condition_colors <- c(
  cancer = "orange",
  normal = "steelblue"
)

# Differential expression status (Task 2)
regulation_colors <- c(
  "Up-regulated"    = "firebrick",
  "Down-regulated"  = "steelblue",
  "Not Significant" = "grey"
)

# Edge retention comparison (Task 3)
edge_colors <- c(
  "both"          = "steelblue",
  "Pearson only"  = "orange",
  "Spearman only" = "#009E73",
  "no edge"       = "grey85"
)

# Hub classification (Task 3)
hub_colors <- c(
  "cancer-only hub" = condition_colors[["cancer"]],
  "normal-only hub" = condition_colors[["normal"]],
  "common hub"      = "limegreen",
  "no hub"          = "grey"
)


# ---- ggplot2 theme and export ------------------------------------------------

theme_project <- function() {
  ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title       = ggplot2::element_text(face = "bold"),
      legend.position  = "top",
      panel.grid.minor = ggplot2::element_blank(),
      strip.text       = ggplot2::element_text(face = "bold")
    )
}

if (requireNamespace("ggplot2", quietly = TRUE)) {
  ggplot2::theme_set(theme_project())
}

# Export ggplot figure as vector PDF in images/
save_plot <- function(plot, name, width = 7, height = 5) {
  ggplot2::ggsave(image_path(paste0(name, ".pdf")), plot, width = width, height = height)
}

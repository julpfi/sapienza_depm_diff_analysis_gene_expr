# config.R - Shared configuration, parameters, palettes, and plot helpers


# ---- Project -----------------------------------------------------------------

project_specifier <- "TCGA-PRAD"
random_seed       <- 1019


# ---- Packages ----------------------------------------------------------------

# Installed in 01_data_preparation.Rmd; verified and loaded in notebooks 02-05
required_packages <- c(
  "TCGAbiolinks", "SummarizedExperiment", "dplyr", "tibble",
  "DESeq2", "ggplot2", "igraph", "minet", "clusterProfiler",
  "org.Hs.eg.db", "patchwork", "SNFtool", "survival", "survminer"
)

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

# Notebooks sit in the project root (working directory when knitting)
root_dir            <- getwd()
data_dir            <- file.path(root_dir, "data")               # local caches (git-ignored)
target_download_dir <- file.path(data_dir, "GDCdata")            # raw GDC downloads
results_dir         <- file.path(root_dir, "results")            # summary CSV tables
image_dir           <- file.path(root_dir, "images")             # vector PDF figures

# Path builders prefixed with project_specifier (e.g. data/TCGA-PRAD_vst.rds)
data_path    <- function(name) file.path(data_dir, paste0(project_specifier, "_", name))
results_path <- function(name) file.path(results_dir, paste0(project_specifier, "_", name))
image_path   <- function(name) file.path(image_dir, paste0(project_specifier, "_", name))


# ---- Caches ------------------------------------------------------------------

dds_cache   <- data_path("dds.rds")   # cached DESeq2 fit (Task 2)
force_deseq <- FALSE                  # TRUE -> recompute DESeq2 fit even if cached


# ---- Analysis parameters -----------------------------------------------------

# Task 2: differential expression
padj_thresh <- 0.01                   # Benjamini-Hochberg FDR cutoff
lfc_thresh  <- log2(4)                # |log2 fold change| cutoff (4-fold)

# Task 3: co-expression networks
cor_method    <- "spearman"           # "pearson" or "spearman"
cor_threshold <- 0.5                  # hard threshold on |rho|
hub_fraction  <- 0.05                 # top 5% of connected nodes by degree

# Task 4: differential co-expression network
z_threshold <- 3                      # hard threshold on Fisher |Z|


# ---- Color palettes ----------------------------------------------------------

color_palette <- c(
  primary   = "orange",
  secondary = "navy",
  tertiary  = "tomato",
  neutral   = "grey"
)

condition_colors <- c(
  cancer = "orange",
  normal = "steelblue"
)

regulation_colors <- c(
  "Up-regulated"    = "firebrick",
  "Down-regulated"  = "steelblue",
  "Not Significant" = "grey"
)

edge_colors <- c(
  "both"          = "steelblue",
  "Pearson only"  = "orange",
  "Spearman only" = "#009E73",
  "no edge"       = "grey85"
)

hub_colors <- c(
  "cancer-only hub" = condition_colors[["cancer"]],
  "normal-only hub" = condition_colors[["normal"]],
  "common hub"      = "limegreen",
  "no hub"          = "grey"
)

# Discrete cluster colors and similarity heatmap ramp (Task 5 PSNs)
cluster_colors <- c("steelblue", "orange", "#009E73", "tomato", "navy", "goldenrod")
heatmap_colors <- grDevices::colorRampPalette(c("white", "orange", "firebrick"))(50)


# ---- Plot theme and export helpers -------------------------------------------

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

# Save a ggplot object as vector PDF in images/
save_plot <- function(plot, name, width = 7, height = 5) {
  ggplot2::ggsave(image_path(paste0(name, ".pdf")), plot, width = width, height = height)
}

# Save a base R / igraph plot expression (wrapped in a zero-arg function) as PDF in images/
save_base_plot <- function(plot_fn, name, width = 10, height = 4.5) {
  grDevices::pdf(image_path(paste0(name, ".pdf")), width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  plot_fn()
}


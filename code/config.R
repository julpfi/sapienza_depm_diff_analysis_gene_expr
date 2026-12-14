# config.R - Shared configuration, parameters, palettes, and plot helpers


# ---- Project -----------------------------------------------------------------

project_specifier <- "TCGA-PRAD"
random_seed       <- 1019


# ---- Packages ----------------------------------------------------------------

# Installed in 01_data_preparation.Rmd; verified and loaded in notebooks 02-05
required_packages <- c(
  "TCGAbiolinks", "SummarizedExperiment", "dplyr", "tibble",
  "DESeq2", "ggplot2", "igraph", "minet", "clusterProfiler",
  "org.Hs.eg.db", "patchwork", "ggrepel", "SNFtool", "survival", "survminer"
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

# Notebooks sit in code/ (working directory when knitting), the project root is one level up
root_dir            <- dirname(getwd())
data_dir            <- file.path(root_dir, "data")               # local caches (git-ignored)
target_download_dir <- file.path(data_dir, "GDCdata")            # raw GDC downloads
results_dir         <- file.path(root_dir, "results")            # summary CSV tables
image_dir           <- file.path(root_dir, "images")             # vector PDF figures (with title)
image_no_title_dir  <- file.path(image_dir, "no_title")          # same figures without title (report)

# Path builders prefixed with project_specifier (e.g. data/TCGA-PRAD_vst.rds)
data_path    <- function(name) file.path(data_dir, paste0(project_specifier, "_", name))
results_path <- function(name) file.path(results_dir, paste0(project_specifier, "_", name))
image_path   <- function(name, title = TRUE) {
  file.path(if (title) image_dir else image_no_title_dir, paste0(project_specifier, "_", name))
}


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
# Color-blind friendly hues

# Single-series plots: data marks in `primary`, fitted/trend lines in `accent`
color_palette <- c(
  primary = "royalblue4",
  accent  = "indianred1",
  neutral = "grey"
)

condition_colors <- c(
  cancer = "indianred",
  normal = "steelblue"
)

# Cancer, normal and differential network side by side (combined Task 3/4 figures)
network_colors <- c(condition_colors, differential = "seagreen")

regulation_colors <- c(
  "Up-regulated"    = "firebrick",
  "Down-regulated"  = "steelblue",
  "Not Significant" = "grey"
)

edge_colors <- c(
  "both"          = "steelblue",
  "Pearson only"  = "darkorange3",
  "Spearman only" = "seagreen",
  "no edge"       = "grey85"
)

# Differential edges (Task 4 subnetwork plot): orange/purple, so they share
# no hue with the red/blue node colors of regulation_colors
diff_edge_colors <- c(
  higher = "darkorange2",   # rho higher in cancer (Z >= z_threshold)
  lower  = "purple4"        # rho lower in cancer (Z <= -z_threshold)
)

# Co-expression edges by sign of rho (neutral greys, negative also dashed)
cor_sign_colors    <- c(positive = "grey25", negative = "grey60")
cor_sign_linetypes <- c(positive = "solid",  negative = "22")

hub_colors <- c(
  "cancer-only hub" = condition_colors[["cancer"]],
  "normal-only hub" = condition_colors[["normal"]],
  "common hub"      = "seagreen",
  "no hub"          = "grey"
)

# Discrete cluster colors (color-blind safe order) and a single-hue
# sequential ramp (white = no similarity -> dark blue = high) for PSN matrices
cluster_colors <- c("dodgerblue3", "darkorange3", "seagreen", "palevioletred3", "skyblue2", "goldenrod3")
heatmap_colors <- grDevices::colorRampPalette(c("white", "lightsteelblue1", "steelblue", "navy"))(50)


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

# Each figure is saved with title (images/) and without title for the report (images/no_title/)
figure_versions <- c("title", "no_title")

# Report figures are saved at their printed size (column or full text width)
report_widths    <- c(column = 3.31, full = 6.85) # inches
report_font_size <- 9                              # pt, base text size of report figures

# Report size: given height, or notebook height scaled to the report width
report_size <- function(width, height, span, report_height = NULL) {
  span <- match.arg(span, names(report_widths))
  w    <- report_widths[[span]]
  c(width = w, height = if (is.null(report_height)) height * w / width else report_height)
}

# Small report text in pt (geom_text size = pt / .pt)
report_small_font_size <- 7.5

# Compact one-line legend for column-width report figures
report_compact_legend <- ggplot2::theme(
  legend.title       = ggplot2::element_blank(),
  legend.text        = ggplot2::element_text(size = report_small_font_size),
  legend.key.spacing = grid::unit(2, "pt"),
  legend.key.size    = grid::unit(0.9, "lines"),
  legend.margin      = ggplot2::margin(0, 0, 0, 0),
  legend.box.spacing = grid::unit(3, "pt")
)

# Change fixed parameters (e.g. size) of all text layers on a copy of the plot
restyle_text_layers <- function(plot, ...) {
  plot$layers <- lapply(plot$layers, function(layer) {
    if (!inherits(layer$geom, c("GeomText", "GeomLabel"))) return(layer)
    # Copy the layer so the original plot stays unchanged
    copy <- rlang::env_clone(layer)
    attributes(copy) <- attributes(layer)
    layer <- copy
    layer$aes_params <- utils::modifyList(layer$aes_params, list(...))
    layer
  })
  plot
}

# Report version: no title, report font size, optional report_tweaks
# (ggplot components or a function of the plot)
report_version <- function(plot, report_tweaks = NULL) {
  report_theme <- ggplot2::theme(text = ggplot2::element_text(size = report_font_size))

  # `&` applies the theme to all panels of a patchwork
  if (inherits(plot, "patchwork")) {
    plot <- plot & report_theme
  } else {
    plot <- plot + ggplot2::labs(title = NULL, subtitle = NULL) + report_theme
  }

  if (is.function(report_tweaks)) {
    plot <- report_tweaks(plot)
  } else if (!is.null(report_tweaks)) {
    plot <- plot + report_tweaks
  }
  plot
}

# Save a ggplot as PDF in images/ (notebook) and images/no_title/ (report)
save_plot <- function(plot, name, width = 7, height = 5,
                      span = "column", report_height = NULL, report_tweaks = NULL) {
  file <- paste0(name, ".pdf")

  if ("title" %in% figure_versions) {
    ggplot2::ggsave(image_path(file), plot, width = width, height = height)
  }
  if ("no_title" %in% figure_versions) {
    plot_report <- report_version(plot, report_tweaks)

    size <- report_size(width, height, span, report_height)
    dir.create(image_no_title_dir, showWarnings = FALSE, recursive = TRUE)
    ggplot2::ggsave(
      image_path(file, title = FALSE), plot_report,
      width = size[["width"]], height = size[["height"]]
    )
  }
}

# Same for base R plots: plot_fn(show_title) draws the plot
save_base_plot <- function(plot_fn, name, width = 10, height = 4.5,
                           span = "full", report_height = NULL) {
  file <- paste0(name, ".pdf")

  for (version in intersect(c("title", "no_title"), figure_versions)) {
    with_title <- version == "title"

    if (with_title) {
      grDevices::pdf(image_path(file), width = width, height = height)
    } else {
      size <- report_size(width, height, span, report_height)
      dir.create(image_no_title_dir, showWarnings = FALSE, recursive = TRUE)
      grDevices::pdf(
        image_path(file, title = FALSE),
        width = size[["width"]], height = size[["height"]], pointsize = report_font_size
      )
    }
    tryCatch(plot_fn(show_title = with_title), finally = grDevices::dev.off())
  }
}


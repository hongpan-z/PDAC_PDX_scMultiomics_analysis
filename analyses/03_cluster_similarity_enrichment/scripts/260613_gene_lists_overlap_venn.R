# ============================================================
# Source     : scripts/260613_gene_lists_overlap_venn.R
# Analysis   : 03_cluster_similarity_enrichment
# Manuscript : Fig 2D-I - Proportional Venn
# ============================================================
# make_eulerr_venn.R
# Copy and paste this entire script into an R session to generate a proportional Venn diagram.
# Requires the 'eulerr' package: install.packages("eulerr") if not already installed.

# =============================================================================
# 1. USER-EDITABLE VARIABLES — Modify these as needed
# =============================================================================

# Input: two vectors
# DEGs
# file_a <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/cluster_DEG/cluster_2_marker_genelist.txt"
# file_b <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395_human_multimodal/cluster_DEG/cluster_1_marker_genelist.txt"
# set_a <- read.table(file_a)$V1
# set_b <- read.table(file_b)$V1

# ChromVAR-derived marker TFs
# file_a <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/366_human_multimodal/cluster_marker_TF/cluster_2_marker_TF.txt"
# file_b <- "/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/Seurat_workspace/395_human_multimodal/cluster_marker_TF/cluster_1_marker_TF.txt"
# df_a <- read.table(file_a, header = TRUE)
# df_b <- read.table(file_b, header = TRUE)
# set_a <- df_a[which(df_a$p_val_adj < 0.1), "gene"]
# set_b <- df_b[which(df_b$p_val_adj < 0.1), "gene"]

# BARTsc-derived key regulators
file_a <- "/sfs/gpfs/tardis/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/BARTsc_workspace/366_human_multimodal/key_regs/366_c2_key_regs.txt"
file_b <- "/sfs/gpfs/tardis/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/BARTsc_workspace/395_human_multimodal/key_regs/395_c1_key_regs.txt"
df_a <- read.table(file_a, header = TRUE)
df_b <- read.table(file_b, header = TRUE)
set_a <- df_a[which(df_a$final_pvalue < 0.05), "TF"]
set_b <- df_b[which(df_b$final_pvalue < 0.05), "TF"]


# Category names (must be length 2)
cat_names <- c("366_2", "395_1")

# Fill colors (must be length 2; e.g., R color names or hex codes)
fill_colors <- c("#0080FE", "#DAA520")

# Font size for labels, quantities, and legend text
font_size <- 24

# Legend position: choose from "bottomright", "bottomleft", "topright", "topleft",
# "bottom", "top", "left", "right", or "none"
legend_position <- "none"

# Output PDF file path
output_pdf <- "/sfs/gpfs/tardis/project/zanglab_project/hz9fq/PDX_project/mouse_PDX_multiome/BARTsc_workspace/plots/eulerr_venn_plot_366_2_395_1_key_reg.pdf"

# PDF dimensions (in inches)
pdf_width  <- 7
pdf_height <- 7

# =============================================================================
# 2. VALIDATION & SETUP
# =============================================================================

if (!requireNamespace("eulerr", quietly = TRUE)) {
  stop("The 'eulerr' package is not installed. Please run: install.packages('eulerr')")
}

library(eulerr)

if (length(cat_names) != 2) {
  stop("'cat_names' must be a character vector of length 2.")
}
if (length(fill_colors) != 2) {
  stop("'fill_colors' must be a character vector of length 2.")
}

# Ensure vectors are character for consistent comparison
set_a <- as.character(set_a)
set_b <- as.character(set_b)

# =============================================================================
# 3. COMPUTE OVERLAPS
# =============================================================================

only_a   <- setdiff(set_a, set_b)
only_b   <- setdiff(set_b, set_a)
both_ab  <- intersect(set_a, set_b)

n_only_a  <- length(only_a)
n_only_b  <- length(only_b)
n_both    <- length(both_ab)
n_union   <- length(union(set_a, set_b))

# =============================================================================
# 4. PRINT COUNTS TO CONSOLE
# =============================================================================

cat("\n========== Overlap Summary ==========\n")
cat(sprintf("%-30s : %d\n", paste0("Unique to ", cat_names[1]), n_only_a))
cat(sprintf("%-30s : %d\n", paste0("Unique to ", cat_names[2]), n_only_b))
cat(sprintf("%-30s : %d\n", "Intersection", n_both))
cat(sprintf("%-30s : %d\n", "Union", n_union))
cat("=====================================\n\n")

# Optionally print the actual elements
# cat(paste0("Only in ", cat_names[1], ": "), paste(only_a, collapse = ", "), "\n")
# cat(paste0("Only in ", cat_names[2], ": "), paste(only_b, collapse = ", "), "\n")
# cat("Intersection: ", paste(both_ab, collapse = ", "), "\n\n")

# =============================================================================
# 5. BUILD EULER OBJECT
# =============================================================================

# Name the list with category names so the legend uses them
counts <- c(
  n_only_a,
  n_only_b,
  n_both
)
names(counts) <- c(
  cat_names[1],
  cat_names[2],
  paste(cat_names, collapse = "&")
)

fit <- euler(counts)

# =============================================================================
# 6. MAP LEGEND POSITION
# =============================================================================

# eulerr's plot() legend accepts either a character 'side' ("right","left",
# "bottom","top","none") or explicit x/y coordinates via 'x' and 'y'.
# We map corner/center positions to x/y and cardinal directions to side.

legend_pars <- if (identical(legend_position, "none")) {
  FALSE
} else if (legend_position %in% c("bottom", "top", "left", "right")) {
  list(
    side = legend_position,
    labels = cat_names,
    col = fill_colors,
    cex = font_size / 12
  )
} else {
  # Corners / custom positions use x, y coordinates
  xy <- switch(legend_position,
    "bottomright" = c(0.95, 0.05),
    "bottomleft"  = c(0.05, 0.05),
    "topright"    = c(0.95, 0.95),
    "topleft"     = c(0.05, 0.95),
    c(0.95, 0.95)  # default fallback
  )
  list(
    x = xy[1],
    y = xy[2],
    labels = cat_names,
    col = fill_colors,
    cex = font_size / 12
  )
}

# =============================================================================
# 7. GENERATE & SAVE PLOT
# =============================================================================

pdf(file = output_pdf, width = pdf_width, height = pdf_height)

p <- plot(fit,
  fills = list(fill = fill_colors, alpha = 0.6),
  edges = list(col = "black", lwd = 2),
  labels = list(col = "black", font = 1, cex = font_size / 12),
  quantities = list(col = "black", font = 2, cex = font_size / 12),
  legend = legend_pars
)

print(p)

invisible(dev.off())

cat(sprintf("PDF saved to: %s\n", normalizePath(output_pdf, mustWork = FALSE)))

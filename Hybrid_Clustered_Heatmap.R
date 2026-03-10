# ==============================================================================
# Title: Dual-Scale Clustered Genomic Heatmap (ComplexHeatmap)
# Description: Generates a high-publication-quality hybrid heatmap combining two 
#              symmetric distance/similarity matrices (e.g., SNP and FastANI).
#              Features hierarchical clustering, dual color gradients, metadata 
#              annotation bars, and an anti-aliased diagonal separator.
# Author: [Your Name / GitHub Handle]
# Date: [Current Date]
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. ENVIRONMENT SETUP (Auto-installs missing packages safely)
# ------------------------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cloud.r-project.org/")
}
required_bioc <- c("ComplexHeatmap")
for (pkg in required_bioc) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}
required_cran <- c("circlize", "grid", "svglite")
for (pkg in required_cran) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE, repos = "https://cloud.r-project.org/")
  }
}

library(ComplexHeatmap)
library(circlize)
library(grid)

# ------------------------------------------------------------------------------
# 1. USER CONFIGURATION
# ------------------------------------------------------------------------------
# File paths for your symmetric matrices
upper_matrix_file <- "data_upper.txt"  # e.g., SNP distances
lower_matrix_file <- "data_lower.txt"  # e.g., FastANI values
output_file       <- "Hybrid_Heatmap.svg"

# Legends setup
upper_legend_title <- "SNP Distance\n[Upper Right]"
lower_legend_title <- "FastANI (%)\n[Lower Left]"
anno_legend_title  <- "Metadata Group"

# Palettes
col_upper_gradient <- c("#311B92", "#5E35B1", "#9575CD", "#D1C4E9", "#F4F5F9") # Purple
col_lower_gradient <- c("#004D40", "#00695C", "#4DB6AC", "#80CBC4", "#F4F5F9") # Green
col_annotation     <- c("GroupA" = "#311B92", "GroupB" = "#00695C", "GroupC" = "#B9F6CA")

# ------------------------------------------------------------------------------
# [OPTIONAL] DUMMY DATA GENERATOR FOR TESTING
# Uncomment the block below to run the script without external files.
# ------------------------------------------------------------------------------
# set.seed(123)
# dummy_strains <- paste0("Strain_", 1:20)
# N <- length(dummy_strains)
# 
# # Mock SNP (Upper)
# mat_upper <- matrix(runif(N*N, 0, 100), N, N, dimnames=list(dummy_strains, dummy_strains))
# mat_upper <- (mat_upper + t(mat_upper))/2; diag(mat_upper) <- 0
# 
# # Mock ANI (Lower)
# mat_lower <- matrix(runif(N*N, 95, 100), N, N, dimnames=list(dummy_strains, dummy_strains))
# mat_lower <- (mat_lower + t(mat_lower))/2; diag(mat_lower) <- 100
# 
# # Mock Metadata
# dummy_metadata <- sample(c("GroupA", "GroupB", "GroupC"), N, replace=TRUE)
# names(dummy_metadata) <- dummy_strains
# 
# write.table(mat_upper, upper_matrix_file, sep="\t", quote=FALSE)
# write.table(mat_lower, lower_matrix_file, sep="\t", quote=FALSE)
# cat("Dummy data generated.\n")

# ------------------------------------------------------------------------------
# 2. DATA LOADING & ALIGNMENT
# ------------------------------------------------------------------------------
mat_up_raw <- read.table(upper_matrix_file, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
mat_lo_raw <- read.table(lower_matrix_file, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)

# Ensure perfect alignment
common_strains <- intersect(rownames(mat_up_raw), rownames(mat_lo_raw))
mat_up <- as.matrix(mat_up_raw[common_strains, common_strains])
mat_lo <- as.matrix(mat_lo_raw[common_strains, common_strains])
N <- length(common_strains)

# Assign Metadata (Modify this logic to read from a metadata table if needed)
# Default behavior: assigns a mock group based on the first letter of the strain name
# metadata_groups <- dummy_metadata[common_strains] # Use this if testing dummy data
metadata_groups <- substr(common_strains, 1, 1) # Fallback heuristic

# ------------------------------------------------------------------------------
# 3. HIERARCHICAL CLUSTERING & COLOR MAPPING
# ------------------------------------------------------------------------------
# Cluster based on the upper matrix (e.g., SNP distance)
hc <- hclust(as.dist(mat_up), method = "average")
ro <- hc$order
inv_ro <- integer(N)
inv_ro[ro] <- 1:N

# Define color functions using circlize
col_fun_up <- colorRamp2(seq(0, max(mat_up, na.rm = TRUE), length.out = 5), col_upper_gradient)
col_fun_lo <- colorRamp2(seq(max(mat_lo, na.rm = TRUE), min(mat_lo, na.rm = TRUE), length.out = 5), col_lower_gradient)

# ------------------------------------------------------------------------------
# 4. ANNOTATION BARS SETUP
# ------------------------------------------------------------------------------
# Expand col_annotation if there are missing categories
unique_groups <- unique(metadata_groups)
missing_groups <- setdiff(unique_groups, names(col_annotation))
if (length(missing_groups) > 0) {
  extra_cols <- rainbow(length(missing_groups))
  names(extra_cols) <- missing_groups
  col_annotation <- c(col_annotation, extra_cols)
}

top_anno <- HeatmapAnnotation(
  Group = metadata_groups,
  col = list(Group = col_annotation),
  show_annotation_name = FALSE, border = TRUE,
  annotation_legend_param = list(Group = list(title = anno_legend_title, title_gp = gpar(fontsize = 11, fontface = "bold")))
)

left_anno <- rowAnnotation(
  Group = metadata_groups,
  col = list(Group = col_annotation),
  show_annotation_name = FALSE, border = TRUE, show_legend = FALSE
)

# ------------------------------------------------------------------------------
# 5. COMPLEXHEATMAP CONSTRUCTION
# ------------------------------------------------------------------------------
ht <- Heatmap(
  mat_up, name = "Base",
  cluster_rows = hc, cluster_columns = hc, 
  top_annotation = top_anno, left_annotation = left_anno,
  rect_gp = gpar(type = "none"), show_heatmap_legend = FALSE,   
  row_names_gp = gpar(fontsize = 8, fontface = "bold"),
  column_names_gp = gpar(fontsize = 8, fontface = "bold"),
  
  cell_fun = function(j, i, x, y, width, height, fill) {
    vr <- inv_ro[i]
    vc <- inv_ro[j]
    if (vr > vc) {
      val <- mat_lo[i, j]
      col <- ifelse(is.na(val), "white", col_fun_lo(val))
    } else if (vr < vc) {
      val <- mat_up[i, j]
      col <- ifelse(is.na(val), "white", col_fun_up(val))
    } else { col <- "white" }
    grid.rect(x, y, width, height, gp = gpar(fill = col, col = "white", lwd = 0.5))
  }
)

leg_up <- Legend(title = upper_legend_title, col_fun = col_fun_up, direction = "vertical", title_gp = gpar(fontsize = 10, fontface = "bold"))
leg_lo <- Legend(title = lower_legend_title, col_fun = col_fun_lo, direction = "vertical", title_gp = gpar(fontsize = 10, fontface = "bold"))

# ------------------------------------------------------------------------------
# 6. EXPORT WITH ANTI-ALIASED DIAGONAL
# ------------------------------------------------------------------------------
svglite(output_file, width = 12, height = 11)
draw(ht, annotation_legend_list = list(leg_up, leg_lo), merge_legend = TRUE)

# Smooth diagonal overlay
decorate_heatmap_body("Base", {
  grid.lines(x = c(0, 1), y = c(1, 0), gp = gpar(col = "white", lwd = 6))
})
dev.off()
cat("Plot successfully generated:", output_file, "\n")
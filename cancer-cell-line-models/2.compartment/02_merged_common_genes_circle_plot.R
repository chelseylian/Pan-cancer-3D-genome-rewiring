# Combined R workflow: common gene selection followed by circle plotting`r`n# The two source scripts are included directly in the original order.`r`n`r`nlibrary(tidyverse)

# 1. Set the input and output directory paths
input_dir <- "output/2.compartment/gene_annotation"

# 2. Read all TXT / BED files in the directory
files <- list.files(
  input_dir,
  pattern = "\\.(txt|bed|tsv)$",
  full.names = TRUE
)

# 3. Define a function to extract a gene list from one file
extract_genes <- function(file) {
  df <- read.delim(
    file,
    header = FALSE,
    sep = "\t",
    stringsAsFactors = FALSE
  )
  
  # Assume the fifth column contains comma-separated genes
  genes <- df[[5]] %>%
    na.omit() %>%
    str_split(",") %>%
    str_trim() %>%
    unique()
  
  return(genes)
}

# 4. Extract genes from each file
gene_list <- lapply(files, extract_genes)

names(gene_list) <- basename(files)

# 5. Extract genes shared by all files
common_genes <- Reduce(intersect, gene_list)

# 6. Save the results
write.table(
  common_genes,
  file = "common_genes.txt",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

# 7. Inspect counts and a subset of the results
length(common_genes)
head(common_genes)
    unlist() %>%

# ============================================================================
# Section 2: Circle plot
# ============================================================================

suppressPackageStartupMessages(library(circlize))


# ----------------------
# Step 1: define gene lists
# ----------------------

cancer_genes <- c(
  "PTEN", "APC", "EGFR", "BRCA1", "RB1",
  "NRAS", "ATM", "ATR", "MDM2", "MDM4",
  "CDK4", "CDK6", "MTOR", "AKT2", "STK11",
  "KEAP1", "NFE2L2", "SMAD4", "NF1", "NF2",
  "IDH1", "IDH2", "EZH2", "MSH2", "MSH6",
  "MLH1", "CHEK2", "PALB2", "POLD1", "ERBB3",
  "MET", "RET", "FGFR1", "JAK1", "JAK3",
  "STAT3", "STAT5A", "NOTCH2", "FBXW7", "TSC2",
  "PIK3CB", "PIK3R1", "MAPK1", "MAP2K1", "MAP2K2",
  "GNAS", "CDC42", "ARID2", "SMARCA4", "SMARCB1",
  "CREBBP", "EP300", "KMT2C", "KMT2D", "TET2",
  "SUZ12", "RUNX1", "NPM1", "GATA2", "MYD88",
  "BCL2", "BCL6", "CDKN1B", "CDH1", "BAP1",
  "MYCL", "SF3B1", "U2AF1", "BCOR", "BIRC5"
)

feature_genes_by_cancer <- list(
  BRCA = c("ADIPOQ-AS1", "MYO16", "CSN3", "GHRH", "ELMOD3"),
  GBM = c("CACNG2", "SLC17A6", "OPRM1", "CRH", "CARD8"),
  NSCLC = c("BPIFA1", "SEC14L3", "NRF1", "GRB10"),
  OS = c("MLXIP", "MUS81", "GNA11", "PCED1A"),
  OV = c("TPPP3", "SPAG9", "SSH1", "DNMT3L"),
  PRAD = c("MMP26", "GPRC6A", "STEAP2-AS1", "ANKRD30A"),
  LAML = c("ASXL1", "MLLT10", "JMJD1C", "LUC7L2")
)


feature_genes <- unlist(feature_genes_by_cancer, use.names = FALSE)
cancer_genes <- cancer_genes[!is.na(cancer_genes) & cancer_genes != ""]
feature_genes <- feature_genes[!is.na(feature_genes) & feature_genes != ""]
feature_genes <- feature_genes[!feature_genes %in% cancer_genes]
combined_genes <- c(cancer_genes, feature_genes)

cat("Total genes:", length(combined_genes), "\n")
cat("Cancer genes:", length(cancer_genes), "\n")
cat("Feature genes:", length(feature_genes), "\n")


# ----------------------
# Step 2: read gene-compartment mappings with base R
# ----------------------

parse_compartment_data <- function(file_path) {
  column_names <- c("chr", "start", "end", "comp_type", "genes")
  raw_data <- read.delim(
    file_path,
    header = FALSE,
    sep = "\t",
    col.names = column_names,
    stringsAsFactors = FALSE,
    quote = "",
    comment.char = "",
    fill = TRUE,
    check.names = FALSE
  )

  if (nrow(raw_data) == 0L) {
    return(setNames(character(0), character(0)))
  }

  gene_lists <- strsplit(as.character(raw_data$genes), ",", fixed = TRUE)
  gene_counts <- lengths(gene_lists)
  expanded_genes <- trimws(unlist(gene_lists, use.names = FALSE))
  expanded_comp_types <- rep(as.character(raw_data$comp_type), gene_counts)

  expanded <- data.frame(
    genes = expanded_genes,
    comp_type = expanded_comp_types,
    stringsAsFactors = FALSE
  )
  expanded <- expanded[
    !is.na(expanded$genes) &
      expanded$genes != "" &
      expanded$genes %in% combined_genes,
    c("genes", "comp_type"),
    drop = FALSE
  ]
  expanded <- unique(expanded)

  setNames(expanded$comp_type, expanded$genes)
}

sample_files <- c(
  "output/2.compartment/gene_annotation/BRCA_gene_annotated.bed",
  "output/2.compartment/gene_annotation/GBM_gene_annotated.bed",
  "output/2.compartment/gene_annotation/NSCLC_gene_annotated.bed",
  "output/2.compartment/gene_annotation/OS_gene_annotated.bed",
  "output/2.compartment/gene_annotation/OV_gene_annotated.bed",
  "output/2.compartment/gene_annotation/PRAD_gene_annotated.bed",
  "output/2.compartment/gene_annotation/MCL_gene_annotated.bed",
  "output/2.compartment/gene_annotation/LAML_gene_annotated.bed",
  "output/2.compartment/gene_annotation/T_ALL_gene_annotated.bed"
)

missing_files <- sample_files[!file.exists(sample_files)]
if (length(missing_files) > 0L) {
  stop(
    "Missing input files:\n  - ",
    paste(missing_files, collapse = "\n  - ")
  )
}

sample_names <- sub("_gene_annotated\\.bed$", "", basename(sample_files))
data_matrix <- matrix(
  "NA",
  nrow = length(combined_genes),
  ncol = length(sample_files),
  dimnames = list(combined_genes, sample_names)
)

for (i in seq_along(sample_files)) {
  comp_dict <- parse_compartment_data(sample_files[i])
  matched_genes <- intersect(combined_genes, names(comp_dict))
  data_matrix[matched_genes, i] <- comp_dict[matched_genes]
}


# ----------------------
# Step 3: calculate the maximum repeated compartment state
# ----------------------

consistency_counts <- apply(data_matrix, 1, function(values) {
  counts <- table(values)
  if (length(counts) == 0L) 0L else max(counts)
})


# ----------------------
# Step 4: draw the circular heatmap
# ----------------------

comp_colors <- c(
  StableA = "#e5404c",
  A2B = "#eda195",
  B2A = "#88c9de",
  StableB = "#3771a5",
  "NA" = "#D3D3D3"
)

unknown_states <- setdiff(unique(as.vector(data_matrix)), names(comp_colors))
if (length(unknown_states) > 0L) {
  stop("Unknown compartment states: ", paste(unknown_states, collapse = ", "))
}

output_pdf <- paste0(
  "output/2.compartment/circle_plot/circleplot_100_base_r.pdf")
output_parent <- dirname(output_pdf)
if (!dir.exists(output_parent)) {
  dir.create(output_parent, recursive = TRUE)
}

pdf(output_pdf, width = 10, height = 10)

n_cancer <- length(cancer_genes)
n_feature <- length(feature_genes)
gap_vector <- c(
  rep(0, n_cancer - 1L),
  5,
  rep(0, n_feature - 1L),
  30
)

circos.par(
  start.degree = 60,
  gap.degree = gap_vector,
  track.margin = c(0, 0),
  canvas.xlim = c(-1.2, 1.2),
  canvas.ylim = c(-1.2, 1.2),
  cell.padding = c(0.001, 0.1, 0.001, 0.1)
)

circos.initialize(
  factors = factor(combined_genes, levels = combined_genes),
  xlim = c(0, 1)
)

circos.track(
  ylim = c(0, 0.8),
  track.height = 0.1,
  bg.border = NA,
  panel.fun = function(x, y) {
    gene <- get.cell.meta.data("sector.index")
    circos.text(
      0.5, 0, gene,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 0.5
    )
  }
)

for (sample_index in seq_along(sample_files)) {
  circos.track(
    ylim = c(0, 1),
    track.height = 0.04,
    bg.border = NA,
    panel.fun = function(x, y) {
      gene <- get.cell.meta.data("sector.index")
      compartment <- data_matrix[gene, sample_index]
      circos.rect(0, 0, 1, 1, col = comp_colors[[compartment]], border = NA)
    }
  )
}

max_count <- max(consistency_counts)
consistency_colors <- colorRampPalette(c("#f3d6fc", "#590472"))(max_count)
circos.track(ylim = c(0, 1), track.height = 0.05, bg.border = NA)
for (gene in combined_genes) {
  count <- consistency_counts[[gene]]
  polygon_x <- c(-0.75, 0, 0.75, 0.45, -0.45)
  polygon_y <- c(0, 0.5, 0, -0.5, -0.5)
  circos.polygon(
    polygon_x,
    polygon_y,
    col = consistency_colors[count],
    border = NA,
    sector.index = gene
  )
}

legend(
  "topleft",
  legend = names(comp_colors),
  fill = comp_colors,
  title = "Compartment Type",
  border = NA,
  bty = "n",
  cex = 0.8
)

legend(
  "left",
  legend = paste(seq_len(max_count), "samples"),
  fill = consistency_colors,
  title = "Consistency",
  border = NA,
  bty = "n",
  cex = 0.8
)

title("Compartment Switching Patterns in Cancer Genes", cex.main = 1.2)

circos.clear()
dev.off()
cat("[OK] Circular plot:", output_pdf, "\n")




###Libraries

library(dplyr)
library(readr)
library(imputeLCMD)
library(pheatmap)
library(ggplot2)
library(tidyr)
library(biomaRt)
library(Seurat)
library(cowplot) 

#########################
# Load proteomics data
#########################

mq_file <- "proteinGroups_normal.txt"
mq <- read_tsv(mq_file)

mq <- mq %>%
  filter(is.na(`Potential contaminant`) | `Potential contaminant` != "+") %>%
  filter(is.na(`Reverse`) | `Reverse` != "+") %>%
  filter(!grepl("^CON__", `Protein IDs`))

#########################
# Extract LFQ intensities
#########################

lfq_cols <- grep("^LFQ intensity", colnames(mq), value = TRUE)
lfq_matrix <- mq %>%
  dplyr::select(all_of(lfq_cols)) %>%
  as.matrix()

rownames(lfq_matrix) <- sapply(strsplit(as.character(mq$`Protein IDs`), ";"), `[`, 1)
colnames(lfq_matrix) <- lfq_cols

#########################
# Grouping
#########################

col_ids <- gsub("LFQ intensity ", "", colnames(lfq_matrix))

group <- rep(NA, length(col_ids))
group[col_ids %in% c("99","101","102","103")] <- "cSCC"
group[col_ids %in% c("104","105","106","107","109","116","117","118","119","120","121","122","123","124")] <- "metast_cSCC"
group[col_ids %in% c("110","111","112","113","114","115")] <- "RDEB_cSCC"
group <- factor(group, levels = c("cSCC","metast_cSCC","RDEB_cSCC"))

#########################
# Norm & imupute
#########################

set.seed(123)
lfq_matrix[lfq_matrix == 0] <- NA
lfq_matrix <- log2(lfq_matrix)
lfq_matrix <- lfq_matrix[rowSums(!is.na(lfq_matrix)) >= 2, ]
lfq_matrix <- impute.MinProb(lfq_matrix, q = 0.01)
lfq_scaled <- t(scale(t(lfq_matrix), center = TRUE, scale = TRUE))

#########################
# Top 50 proteins by log fold
#########################
group_means <- sapply(levels(group), function(g) {
  rowMeans(lfq_scaled[, group == g, drop = FALSE])
})

group_means_df <- as.data.frame(group_means) %>%
  mutate(Protein_ID = rownames(group_means)) %>%
  rowwise() %>%
  mutate(max_logFC = max(abs(cSCC - metast_cSCC),
                         abs(cSCC - RDEB_cSCC),
                         abs(metast_cSCC - RDEB_cSCC))) %>%
  ungroup()

top50_logFC <- group_means_df %>%
  arrange(desc(max_logFC)) %>%
  slice(1:50)

lfq_top50_all <- lfq_scaled[top50_logFC$Protein_ID, ]

#########################
# Heatmap
#########################
annotation_col <- data.frame(Group = group)
rownames(annotation_col) <- colnames(lfq_top50_all)

group_colors <- c("cSCC" = "orchid4",
                  "metast_cSCC" = "olivedrab4",
                  "RDEB_cSCC" = "darkcyan")

pheatmap(lfq_top50_all,
         show_rownames = TRUE,
         show_colnames = TRUE,
         annotation_col = annotation_col,
         annotation_colors = list(Group = group_colors),
         scale = "row",
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         main = "Top 50 Proteins by Max LogFC",
         fontsize_row = 6,
         fontsize_col = 8)

#########################
# Heatmap 2
#########################

rownames(lfq_top50_all) <- sapply(strsplit(rownames(lfq_top50_all), ";"), `[`, 1)
rownames(lfq_top50_all) <- sub(".*\\|(.*?)\\|.*", "\\1", rownames(lfq_top50_all))

rownames(lfq_top50_all) <- sapply(strsplit(rownames(lfq_top50_all), ";"), `[`, 1)

annotation_col <- data.frame(Group = group)
rownames(annotation_col) <- colnames(lfq_top50_all)

group_colors <- c("cSCC" = "orchid4",
                  "metast_cSCC" = "olivedrab4",
                  "RDEB_cSCC" = "darkcyan")

pheatmap(lfq_top50_all,
         show_rownames = TRUE,
         show_colnames = TRUE,
         annotation_col = annotation_col,
         annotation_colors = list(Group = group_colors),
         scale = "row",
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         main = "Top 50 Proteins by Max LogFC",
         fontsize_row = 5,   
         fontsize_col = 6)

#########################
# Protein → Gene mapping
#########################

ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

heatmap_accessions <- sapply(strsplit(rownames(lfq_top50_all), "\\|"), `[`, 2)

protein_to_gene <- getBM(
  attributes = c("uniprotswissprot", "hgnc_symbol"),
  filters = "uniprotswissprot",
  values = heatmap_accessions,
  mart = ensembl
)


heatmap_mapping <- data.frame(
  Protein_ID = rownames(lfq_top50_all),
  UniProt = heatmap_accessions
) %>%
  left_join(protein_to_gene, by = c("UniProt" = "uniprotswissprot"))

heatmap_genes <- unique(na.omit(heatmap_mapping$hgnc_symbol))

#########################
# Dot plot for mapped genes
#########################

heatmap_genes_mapped <- unique(na.omit(heatmap_mapping$hgnc_symbol))

avg_expr <- AverageExpression(
  rdebr_integrated,
  features = intersect(heatmap_genes_mapped, rownames(rdebr_integrated)),
  group.by = "orig.ident",
  assays = "RNA",
  slot = "data"
)$RNA %>% as.data.frame() %>% tibble::rownames_to_column("GeneName")


all_genes <- tibble::tibble(GeneName = heatmap_genes_mapped) %>%
  left_join(avg_expr, by = "GeneName")


top50_long <- all_genes %>%
  tidyr::pivot_longer(-GeneName, names_to = "Group", values_to = "MeanExpr")

top50_long <- top50_mapped %>%
  dplyr::select(GeneName, cSCC, metast_cSCC, RDEB_cSCC, max_logFC) %>%
  pivot_longer(
    cols = c(cSCC, metast_cSCC, RDEB_cSCC),
    names_to = "Group",
    values_to = "MeanExpr"
  )


top50_long$GeneName <- factor(top50_long$GeneName,
                              levels = top50_mapped %>%
                                arrange(desc(max_logFC)) %>%
                                pull(GeneName))

ggplot(top50_long, aes(x = Group, y = GeneName, size = abs(MeanExpr), color = MeanExpr)) +
  geom_point() +
  scale_color_gradient2(low = "yellow1", mid = "cyan4", high = "purple4", midpoint = 0) +
  scale_size(range = c(2,6)) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 6),
    axis.text.x = element_text(size = 8),
    panel.grid.major.y = element_line(color = "grey80", linetype = "dashed"),
    panel.grid.major.x = element_line(color = "grey90", linetype = "dashed"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    title = "Dot Plot of Top 50 Proteins by Group",
    x = "Group",
    y = "Gene",
    color = "Mean Expr (scaled LFQ)",
    size = "Abs(Mean Expr)"
  )

#########################
# Load single cell data
#########################

rdebr1_wound    <- UpdateSeuratObject(readRDS("GSM5492935_RDEB1_wound.rds"))
rdebr1_nonwound <- UpdateSeuratObject(readRDS("GSM5492936_RDEB1_nonwound.rds"))
rdebr2_native   <- UpdateSeuratObject(readRDS("GSM5492940_RDEB2_native.rds"))

samples <- list(RDEB1_wound = rdebr1_wound,
                RDEB1_nonwound = rdebr1_nonwound,
                RDEB2_native = rdebr2_native)


features <- SelectIntegrationFeatures(samples, nfeatures = 3000)
samples  <- PrepSCTIntegration(samples, anchor.features = features)
anchors  <- FindIntegrationAnchors(samples, normalization.method = "SCT",
                                   anchor.features = features)
rdebr_integrated <- IntegrateData(anchors, normalization.method = "SCT")

rdebr_integrated <- RunPCA(rdebr_integrated) %>%
  RunUMAP(dims = 1:30) %>%
  FindNeighbors(dims = 1:30) %>%
  FindClusters(resolution = 0.5)

#########################
# Extract common genes
#########################

sc_genes <- rownames(rdebr_integrated)
common_genes <- intersect(heatmap_genes, sc_genes)

cat("Common genes:", length(common_genes), "\n")

#########################
# Plot
#########################

DotPlot(rdebr_integrated, features = common_genes, group.by = "orig.ident") +
  scale_color_gradient(low = "lightgrey", high = "red") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Common Proteomics–scRNA Genes",
       x = "Sample", y = "Gene")

matching_genes <- common_genes  

df_wound <- mean_expr_per_sample(rdebr1_wound, "RDEB1_wound", matching_genes)
df_nonwound <- mean_expr_per_sample(rdebr1_nonwound, "RDEB1_nonwound", matching_genes)
df_native <- mean_expr_per_sample(rdebr2_native, "RDEB2_native", matching_genes)

dotplot_data <- bind_rows(df_wound, df_nonwound, df_native)

ggplot(dotplot_data, aes(x = Sample, y = Gene, size = MeanExpr, color = MeanExpr)) +
  geom_point() +
  scale_color_viridis_c(option = "magma") +
  theme_minimal() +
  labs(title = "Dot plot of common genes (scRNA integration)",
       x = "Sample", y = "Gene", color = "Mean Expression", size = "Mean Expression") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom",
        legend.box = "horizontal")

#########################
# Plot overlapping genes num = 11
#########################

genes_to_plot <- common_genes

Idents(rdebr_integrated) <- "orig.ident"

genes_to_plot <- common_genes  # the 11 overlapping genes

df_mean <- data.frame(
  Gene = character(),
  Sample = character(),
  MeanExpr = numeric()
)

for (sample_name in unique(rdebr_integrated$orig.ident)) {
  cells <- WhichCells(rdebr_integrated, idents = sample_name)
  mean_expr <- rowMeans(rdebr_integrated[genes_to_plot, cells]@assays$SCT@data)
  
  df_mean <- rbind(df_mean, data.frame(
    Gene = names(mean_expr),
    Sample = sample_name,
    MeanExpr = mean_expr
  ))
}

### Mean Expression

p_mean <- ggplot(df_mean, aes(x = Sample, y = Gene, size = MeanExpr, color = MeanExpr)) +
  geom_point() +
  scale_color_gradient(low = "lightblue", high = "red") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Mean Expression", size = "Mean Expr", color = "Mean Expr")

### Z score

scaled_mat <- ScaleData(rdebr_integrated, features = genes_to_plot, do.center = TRUE, do.scale = TRUE)@assays$SCT@scale.data

df_scaled <- data.frame(
  Gene = character(),
  Sample = character(),
  ScaledExpr = numeric()
)

for (sample_name in unique(rdebr_integrated$orig.ident)) {
  cells <- WhichCells(rdebr_integrated, idents = sample_name)
  scaled_expr <- rowMeans(scaled_mat[genes_to_plot, cells, drop = FALSE])
  
  df_scaled <- rbind(df_scaled, data.frame(
    Gene = names(scaled_expr),
    Sample = sample_name,
    ScaledExpr = scaled_expr
  ))
}

p_scaled <- ggplot(df_scaled, aes(x = Sample, y = Gene, size = ScaledExpr, color = ScaledExpr)) +
  geom_point() +
  scale_color_gradient2(low = "yellow1", mid = "cyan4", high = "purple4", midpoint = 0) +
  scale_size(range = c(2, 6)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Scaled Expression (Z-score)", size = "Scaled Expr", color = "Scaled Expr")


cowplot::plot_grid(p_mean, p_scaled, ncol = 2)

### Fin
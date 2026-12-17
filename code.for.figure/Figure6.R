## =========================
## Figure_6
## =========================
setwd("/home/jinxiuyuan/Proj_scCellFishing/paper/section6/figure")

library(Seurat)
library(dplyr)
library(ggplot2)
library(purrr)
library(tibble)
library(tidyr)
library(ggpubr)

strategy_colors <- c("Single method" = "#0260A2","Two-method ensemble" = "#AD0F09","Three-method ensemble" = "#EEB542")

strategy_labels <- c(
  "aKNNO" = "aKNNO",
  "RareQ" = "RareQ",
  "CellSIUS" = "CellSIUS",
  
  "aKNNO_RareQ_union"    = "aKNNO + RareQ\nunion",
  "aKNNO_CellSIUS_union" = "aKNNO + CellSIUS\nunion",
  "RareQ_CellSIUS_union" = "RareQ + CellSIUS\nunion",
  
  "aKNNO_RareQ_intersection"    = "aKNNO + RareQ\nintersection",
  "aKNNO_CellSIUS_intersection" = "aKNNO + CellSIUS\nintersection",
  "RareQ_CellSIUS_intersection" = "RareQ + CellSIUS\nintersection",
  
  "three_union" = "Three-method\nunion",
  "three_majority" = "Three-method\nmajority",
  "three_intersection" = "Three-method\nintersection"
)


load("/home/jinxiuyuan/Proj_scCellFishing/RareAtlas/dataset/FetalLung_2024NC_Wong/data.rds")
samplename           <- data$sample_name %>% table %>% names 
DefaultAssay(data)   <- "RNA"

base_dir <- "/home/jinxiuyuan/Proj_scCellFishing/RareAtlas/output/FetalLung_2024NC_Wong"

read_one_sample <- function(sample_id) {
  
  finalclusters_aKNNO <- read.table(paste0(base_dir,"/aKNNO/FetalLung_2024NC_Wong_",sample_id,"_aKNNO_finalcluster.txt"),
                                    sep = ",", header = TRUE, row.names = 1, stringsAsFactors = FALSE)
  
  finalclusters_RareQ <- read.table(paste0(base_dir,"/RareQ/FetalLung_2024NC_Wong_",sample_id,"_RareQ_finalcluster.txt"),
                                    sep = ",", header = TRUE, row.names = 1, stringsAsFactors = FALSE)
  
  finalclusters_CellSIUS <- read.table(paste0(base_dir,"/CellSIUS/FetalLung_2024NC_Wong_",sample_id,"_CellSIUS_finalcluster.txt"),
                                       sep = ",", header = TRUE, row.names = 1, stringsAsFactors = FALSE)
  
  cell_id <- rownames(finalclusters_aKNNO)
  
  stopifnot(setequal(cell_id, rownames(finalclusters_RareQ)),
            setequal(cell_id, rownames(finalclusters_CellSIUS)))
  
  finalclusters_RareQ <- finalclusters_RareQ[cell_id, , drop = FALSE]
  finalclusters_CellSIUS <- finalclusters_CellSIUS[cell_id, , drop = FALSE]
  
  df <- data.frame(sample = sample_id,
                   cell_id = cell_id,
                   aKNNO_cluster = as.character(finalclusters_aKNNO$cluster),
                   RareQ_cluster = as.character(finalclusters_RareQ$cluster),
                   CellSIUS_cluster = as.character(finalclusters_CellSIUS$cluster),
                   stringsAsFactors = FALSE)
  
  return(df)
}

cluster_wide <- map_dfr(samplename, read_one_sample)


## =========================
## Figure 6a ----
## =========================
rare_cut <- 0.01
min_cells <- 3

cluster_long <- cluster_wide %>%
  pivot_longer(
    cols = c(aKNNO_cluster, RareQ_cluster, CellSIUS_cluster),
    names_to = "method",
    values_to = "cluster"
  ) %>%
  mutate(
    method = sub("_cluster$", "", method),
    cluster = as.character(cluster)
  )

cluster_candidate <- cluster_long %>%
  group_by(sample, method) %>%
  mutate(total_cells = n_distinct(cell_id)) %>%
  group_by(sample, method, cluster) %>%
  mutate(
    cluster_cells = n_distinct(cell_id),
    cluster_prop = cluster_cells / dplyr::first(total_cells)
  ) %>%
  ungroup() %>%
  mutate(
    candidate_rare = cluster_cells >= min_cells &
      cluster_prop <= rare_cut
  )


ensemble_vote <- cluster_candidate %>%
  group_by(sample, cell_id) %>%
  summarise(aKNNO = any(method == "aKNNO" & candidate_rare, na.rm = TRUE),
            RareQ = any(method == "RareQ" & candidate_rare, na.rm = TRUE),
            CellSIUS = any(method == "CellSIUS" & candidate_rare, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(vote = as.integer(aKNNO) + as.integer(RareQ) + as.integer(CellSIUS),
         
         support_pattern = case_when(
           vote == 0 ~ "None",
           
           aKNNO & !RareQ & !CellSIUS ~ "aKNNO only",
           !aKNNO & RareQ & !CellSIUS ~ "RareQ only",
           !aKNNO & !RareQ & CellSIUS ~ "CellSIUS only",
           
           aKNNO & RareQ & !CellSIUS ~ "aKNNO + RareQ",
           aKNNO & !RareQ & CellSIUS ~ "aKNNO + CellSIUS",
           !aKNNO & RareQ & CellSIUS ~ "RareQ + CellSIUS",
           
           aKNNO & RareQ & CellSIUS ~ "All three"
         ),
         
         support_level = case_when(
           vote == 0 ~ "Not detected",
           vote == 1 ~ "Single-method detection",
           vote == 2 ~ "Two-method consensus",
           vote == 3 ~ "Three-method consensus"
         ),
         
         aKNNO_RareQ_union = aKNNO | RareQ,
         aKNNO_RareQ_intersection = aKNNO & RareQ,
         aKNNO_CellSIUS_union = aKNNO | CellSIUS,
         aKNNO_CellSIUS_intersection = aKNNO & CellSIUS,
         RareQ_CellSIUS_union = RareQ | CellSIUS,
         RareQ_CellSIUS_intersection = RareQ & CellSIUS,
         
         three_union = aKNNO | RareQ | CellSIUS,
         three_majority = vote >= 2,
         three_intersection = aKNNO & RareQ & CellSIUS
  )


strategy_columns <- c(
  "aKNNO",
  "RareQ",
  "CellSIUS",
  
  "aKNNO_RareQ_union",
  "aKNNO_RareQ_intersection",
  "aKNNO_CellSIUS_union",
  "aKNNO_CellSIUS_intersection",
  "RareQ_CellSIUS_union",
  "RareQ_CellSIUS_intersection",
  
  "three_union",
  "three_majority",
  "three_intersection"
)


ensemble_long <- ensemble_vote %>%
  dplyr::select(
    sample,
    cell_id,
    vote,
    support_pattern,
    support_level,
    all_of(strategy_columns)
  ) %>%
  pivot_longer(
    cols = all_of(strategy_columns),
    names_to = "strategy",
    values_to = "predicted_rare"
  ) %>%
  mutate(
    strategy_type = case_when(
      strategy %in% c("aKNNO", "RareQ", "CellSIUS") ~ "Single method",
      grepl("^three_", strategy) ~ "Three-method ensemble",
      TRUE ~ "Two-method ensemble"
    )
  )


min_cells <- 3

truth <- data[[]] %>%
  rownames_to_column("cell_id") %>%
  transmute(
    cell_id = as.character(cell_id),
    sample = as.character(sample_name),
    all_cell_type = as.character(all_cell_type)
  ) %>%
  group_by(sample, all_cell_type) %>%
  mutate(n_celltype = n()) %>%
  ungroup() %>%
  group_by(sample) %>%
  mutate(
    total_cells = n_distinct(cell_id),
    celltype_prop = n_celltype / total_cells,
    annotation_rare = celltype_prop <= rare_cut,
    
    evaluation_eligible =
      !(annotation_rare & n_celltype < min_cells),
    
    true_rare_cell =
      annotation_rare & n_celltype >= min_cells
  ) %>%
  ungroup()


evaluation_data <- ensemble_long %>%
  left_join(
    truth %>%
      dplyr::select(sample, cell_id, all_cell_type, n_celltype,
                    celltype_prop, evaluation_eligible, true_rare_cell),
    by = c("sample", "cell_id")
  )

evaluation_data <- evaluation_data %>%
  filter(evaluation_eligible)

evaluation_metrics <- evaluation_data %>%
  group_by(sample, strategy_type, strategy) %>%
  summarise(
    TP = sum(predicted_rare & true_rare_cell),
    FP = sum(predicted_rare & !true_rare_cell),
    FN = sum(!predicted_rare & true_rare_cell),
    TN = sum(!predicted_rare & !true_rare_cell),
    
    n_predicted = sum(predicted_rare),
    n_true_rare = sum(true_rare_cell),
    
    precision = ifelse(TP + FP > 0, TP / (TP + FP), NA_real_),
    recall = ifelse(TP + FN > 0, TP / (TP + FN), NA_real_),
    
    F1 = ifelse(2 * TP + FP + FN > 0, 2 * TP / (2 * TP + FP + FN), NA_real_),
    F0.5 = ifelse(1.25 * TP + 0.25 * FN + FP > 0, 1.25 * TP / (1.25 * TP + 0.25 * FN + FP), NA_real_),
    
    .groups = "drop"
  )

make_metric_boxplot <- function(metric_name, add_wilcox = FALSE) {
  
  plot_data <- evaluation_metrics %>%
    transmute(sample, strategy_type, strategy, value = .data[[metric_name]]) %>%
    filter(!is.na(value))
  
  strategy_order_df <- plot_data %>%
    group_by(strategy) %>%
    summarise(median_value = median(value), q25_value = quantile(value, 0.25), .groups = "drop") %>%
    arrange(desc(median_value), desc(q25_value))
  
  ensemble_order <- strategy_order_df %>%
    filter(!strategy %in% c("aKNNO", "RareQ", "CellSIUS")) %>%
    pull(strategy)
  
  single_order <- strategy_order_df %>%
    filter(strategy %in% c("aKNNO", "RareQ", "CellSIUS")) %>%
    pull(strategy)
  
  strategy_order <- c(ensemble_order, single_order)
  plot_data <- plot_data %>% mutate(strategy = factor(strategy, levels = strategy_order))
  
  if (add_wilcox) {
    
    wilcox_all <- purrr::map_dfr(ensemble_order, function(s) {
      paired_data <- plot_data %>%
        mutate(strategy = as.character(strategy)) %>%
        filter(strategy %in% c(s, "aKNNO")) %>%
        dplyr::select(sample, strategy, value) %>%
        tidyr::pivot_wider(names_from = strategy, values_from = value, values_fn = median)
      
      keep <- complete.cases(paired_data[, c(s, "aKNNO")])
      test <- wilcox.test(paired_data[[s]][keep], paired_data[["aKNNO"]][keep],
                          paired = TRUE, exact = FALSE, alternative = "two.sided")
      
      tibble(
        strategy = s,
        n = sum(keep),
        median_difference = median(paired_data[[s]][keep] - paired_data[["aKNNO"]][keep]),
        p = test$p.value
      )
    }) %>%
      mutate(
        p.signif = case_when(
          p < 0.001 ~ "***",
          p < 0.01  ~ "**",
          p < 0.05  ~ "*",
          TRUE      ~ "ns"
        )
      )
    
    annotation_strategies <- c(
      "three_intersection",
      "aKNNO_CellSIUS_intersection",
      "RareQ_CellSIUS_intersection",
      "aKNNO_RareQ_intersection",
      "three_majority"
    )
    
    missing_strategies <- setdiff(annotation_strategies, ensemble_order)
    
    wilcox_annotation <- wilcox_all %>%
      filter(strategy %in% annotation_strategies) %>%
      mutate(
        x1 = match(strategy, strategy_order),
        x2 = match("aKNNO", strategy_order),
        span = abs(x2 - x1)
      ) %>%
      arrange(span) %>%
      mutate(
        y.position = seq(1.05, 1.25, length.out = n()),
        y.tip = y.position - 0.02,
        y.label = y.position + 0.015
      )
    
    print(wilcox_all)
  }
  
  y_upper <- if (add_wilcox) 1.28 else 1
  
  p <- ggplot(plot_data, aes(x = strategy, y = value, fill = strategy_type)) +
    geom_point(aes(color = strategy_type), size = 0.8,
               position = position_jitter(width = 0.15, height = 0, seed = 123)) +
    geom_boxplot(width = 0.7, alpha = 0.6, outlier.shape = NA) +
    scale_y_continuous(limits = c(0, y_upper), breaks = seq(0, 1, 0.25)) +
    scale_x_discrete(labels = strategy_labels) +
    scale_fill_manual(values = strategy_colors) +
    scale_color_manual(values = strategy_colors) +
    labs(x = NULL, y = metric_name) +
    theme_bw() +
    theme(
      panel.grid = element_blank(),
      legend.position = "none",
      axis.text.x = element_text(size = 12, angle = 45, hjust = 1, color = "black"),
      axis.text.y = element_text(size = 12, color = "black"),
      axis.title.y = element_text(size = 14, color = "black")
    )
  
  if (add_wilcox) {
    p <- p +
      geom_segment(data = wilcox_annotation,
                   aes(x = x1, xend = x2, y = y.position, yend = y.position),
                   inherit.aes = FALSE, linewidth = 0.3) +
      geom_segment(data = wilcox_annotation,
                   aes(x = x1, xend = x1, y = y.position, yend = y.tip),
                   inherit.aes = FALSE, linewidth = 0.3) +
      geom_segment(data = wilcox_annotation,
                   aes(x = x2, xend = x2, y = y.position, yend = y.tip),
                   inherit.aes = FALSE, linewidth = 0.3) +
      geom_text(data = wilcox_annotation,
                aes(x = (x1 + x2) / 2, y = y.label, label = p.signif),
                inherit.aes = FALSE, size = 4)
  }
  
  p
}


p1 <- make_metric_boxplot("precision", add_wilcox = TRUE)
p1
ggsave(p1, filename = "Fig6a.precision.0.01.sig.pdf",width= 7, height= 4.5, units='in')

p2 <- make_metric_boxplot("recall", add_wilcox = TRUE)
p2
ggsave(p2, filename = "FigS12a.recall.0.01.sig.pdf",width= 7, height= 4.5, units='in')


## =========================
## Figure 6c ----
## =========================
sample_i <- samplename[9]  #9 28

high_conf_cells <- ensemble_vote %>%
  filter(sample == sample_i, three_intersection) %>%
  pull(cell_id)
length(high_conf_cells)

rare_obj <- subset(data, cells = high_conf_cells)
DefaultAssay(rare_obj) <- "RNA"

rare_obj <- NormalizeData(rare_obj, verbose = FALSE)
rare_obj <- FindVariableFeatures(rare_obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
rare_obj <- ScaleData(rare_obj, features = VariableFeatures(rare_obj), verbose = FALSE)
rare_obj <- RunPCA(rare_obj, features = VariableFeatures(rare_obj), npcs = 30, verbose = FALSE)
rare_obj <- FindNeighbors(rare_obj)
rare_obj <- FindClusters(rare_obj, algorithm = 1, verbose = FALSE)
rare_obj <- RunUMAP(rare_obj, dims = 1:30, verbose = FALSE)

celltype_cols <- c(
  "aM-like cells"                       = "#D9485F",
  "NRGN+ cells"                         = "#E88C2F",
  "Schwann"                             = "#7E57C2",
  "Chondrocyte"                         = "#9C6B3E",
  "Monocyte/macrophage precursor cells" = "#E85D68",
  "pDC"                                 = "#3F78B5",
  "Plasma cell"                         = "#9B45B4",
  "Cycling B cells"                     = "#C45AA6",
  "B-cells"                             = "#6650A4",
  "Erythrocyte-like EC-2"               = "#249A91",
  "Cycling lymphoctyes"                 = "#56A85B",
  "Aerocyte"                            = "#2FA7C9"
)


## =========================
## Figure 6c ----
## =========================
consensus_clustering <- function(cluster_df) {
  methods <- c("aKNNO", "RareQ", "CellSIUS")
  labels  <- lapply(cluster_df[methods], as.character)
  n_cells <- nrow(cluster_df)
  
  distance <- numeric(as.double(n_cells) * (n_cells - 1) / 2)
  offset <- 0
  
  for (i in seq_len(n_cells - 1L)) {
    j <- seq.int(i + 1L, n_cells)
    disagreements <- (labels[[1]][j] != labels[[1]][i]) +
      (labels[[2]][j] != labels[[2]][i]) +
      (labels[[3]][j] != labels[[3]][i])
    distance[offset + seq_along(j)] <- disagreements / 3
    offset <- offset + length(j)
  }
  
  attr(distance, "Size") <- n_cells
  class(distance) <- "dist"
  
  tree <- stats::hclust(distance, method = "single")
  data.frame(cell_id = cluster_df$cell_id,
             consensus_cluster = unname(stats::cutree(tree, h = 1 / 3)))
}

sample_clusters <- cluster_wide %>%
  filter(sample == sample_i) %>%
  transmute(cell_id, aKNNO = aKNNO_cluster, RareQ = RareQ_cluster, CellSIUS = CellSIUS_cluster)

idx <- match(colnames(rare_obj), sample_clusters$cell_id)

cluster_df <- sample_clusters[idx, ]
consensus_result <- consensus_clustering(cluster_df)

rare_obj$consensus_cluster <- factor(consensus_result$consensus_cluster)

umap_xy <- as.data.frame(Embeddings(rare_obj, reduction = "umap"))
colnames(umap_xy)[1:2] <- c("UMAP_1", "UMAP_2")

umap_df <- umap_xy %>%
  rownames_to_column("cell_id") %>%
  left_join(
    rare_obj[[]] %>%
      rownames_to_column("cell_id") %>%
      dplyr::select(cell_id, consensus_cluster, seurat_clusters, all_cell_type),
    by = "cell_id"
  ) %>%
  left_join(
    truth %>%
      filter(sample == sample_i) %>%
      dplyr::select(cell_id, true_rare_cell),
    by = "cell_id"
  ) %>%
  mutate(Plot_celltype = if_else(true_rare_cell, as.character(all_cell_type), "Non-rare"))


celltype_levels <- c(setdiff(unique(umap_df$Plot_celltype), "Non-rare"), "Non-rare")
umap_df$Plot_celltype <- factor(umap_df$Plot_celltype, levels = celltype_levels)

p3 <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2)) +
  geom_text(aes(label = consensus_cluster, color = Plot_celltype), size = 3.5) +
  scale_color_manual(values = celltype_cols) +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Cell type") +
  theme_classic() +
  theme(legend.position = "right",
        axis.title = element_text(size = 12, color = "black"),
        axis.ticks = element_blank(),
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 9))

p3
ggsave("Fig.6c.consensus_umap.pdf", plot = p3, width = 7, height = 4, units = "in")


## =========================
## Figure 6d ----
## =========================
consensus_annotation <- umap_df %>%
  dplyr::count(consensus_cluster, Plot_celltype, name = "n") %>%
  group_by(consensus_cluster) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

p4 <- ggplot(consensus_annotation,
                       aes(x = consensus_cluster, y = prop, fill = Plot_celltype)) +
  geom_col(width = 0.75, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = celltype_cols) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     breaks = c(0, 0.25, 0.5, 0.75, 1), expand = c(0, 0)) +
  labs(x = "Consensus cluster", y = "Cell proportion", fill = "Cell type") +
  theme_classic() +
  theme(axis.title = element_text(size = 12, color = "black"),
        axis.text = element_text(size = 11, color = "black"),
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 9))

p4
ggsave("Fig.6d.consensus_composition.pdf", plot = p4, width = 12, height = 4.5, units = "in")


## =========================
## Figure S12d_1 ----
## =========================
p5 <- ggplot(umap_df, aes(x = UMAP_1, y = UMAP_2)) +
  geom_text(aes(label = seurat_clusters, color = Plot_celltype), size = 3.5) +
  scale_color_manual(values = celltype_cols) +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Cell type") +
  theme_classic() +
  theme(legend.position = "right",
        axis.title = element_text(size = 12, color = "black"),
        axis.ticks = element_blank(),
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 9))
p5
ggsave(p5, filename = "FigS12d_1.p_umap_louvain.pdf",width= 7, height= 4, units='in')


## =========================
## Figure S12d_2 ----
## =========================
cluster_annotation <- umap_df %>%
  dplyr::count(seurat_clusters, Plot_celltype, name = "n") %>%
  group_by(seurat_clusters) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

p6 <- ggplot(cluster_annotation,aes(x = seurat_clusters, y = prop, fill = Plot_celltype)) +
  geom_col(width = 0.75, color = "white", linewidth = 0.3) +
  scale_fill_manual(values = celltype_cols) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    expand = c(0, 0)
  ) +
  labs(x = "Louvain cluster",  y = "Cell proportion", fill = "Cell type") +
  theme_classic() +
  theme(axis.title = element_text(size = 12, color = "black"),
        axis.text = element_text(size = 11, color = "black"),
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 9))
p6
ggsave(p6, filename = "FigS12d_2.p_composition_louvain.pdf",width= 12, height= 4.5, units='in')


## =========================
## Figure S12e_1 ----
## =========================
marker_gene <- "CCL3"

sample_meta <- data[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(sample_name == sample_i)

cluster0_cells <- rare_obj[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(seurat_clusters == 0) %>%
  pull(cell_id)

expr_df <- FetchData(data, vars = marker_gene, cells = sample_meta$cell_id) %>%
  rownames_to_column("cell_id")

am_df <- sample_meta %>%
  filter(all_cell_type == "aM-like cells") %>%
  dplyr::select(cell_id) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Annotated aM-like cells")

cluster0_df <- tibble(cell_id = cluster0_cells) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Louvain cluster 0")

non_am_df <- sample_meta %>%
  filter(all_cell_type != "aM-like cells") %>%
  dplyr::select(cell_id) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Non-aM-like cells")

plot_marker <- bind_rows(am_df, cluster0_df, non_am_df) %>%
  mutate(Group = factor(Group, levels = c("Annotated aM-like cells",
                                          "Louvain cluster 0",
                                          "Non-aM-like cells")))

comparisons <- list(
  c("Annotated aM-like cells", "Louvain cluster 0"),
  c("Annotated aM-like cells", "Non-aM-like cells"),
  c("Louvain cluster 0", "Non-aM-like cells")
)

p7 <- ggplot(plot_marker, aes(x = Group, y = .data[[marker_gene]], fill = Group)) +
  geom_violin(trim = FALSE, scale = "width", linewidth = 0.5, alpha = 0.7) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.4) +
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.format",
    label.y = max(plot_marker[[marker_gene]], na.rm = TRUE) * 1.25,
    step.increase = 0.08,
    size = 4
  ) +
  scale_fill_manual(values = c(
    "Annotated aM-like cells" = "#D9485F",
    "Louvain cluster 0" = "#E9A4AE",
    "Non-aM-like cells" = "#D0D0D0"
  )) +
  labs(x = NULL, y = paste0(marker_gene, " expression level")) +
  theme_classic() +
  theme(legend.position = "right",
        axis.title.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 11, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"))
p7
ggsave(p7, filename = "FigS12e_1.p_marker_C0.pdf",width= 6, height= 4, units='in')


## =========================
## Figure 6e_1
## =========================
cluster1_cells <- rare_obj[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(as.character(consensus_cluster) == "1") %>%
  pull(cell_id)

cluster1_df <- tibble(cell_id = cluster1_cells) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Consensus cluster 1")

plot_marker_consensus <- bind_rows(am_df, cluster1_df, non_am_df) %>%
  mutate(Group = factor(Group, levels = c("Annotated aM-like cells",
                                          "Consensus cluster 1",
                                          "Non-aM-like cells")))

comparisons_consensus <- list(
  c("Annotated aM-like cells", "Consensus cluster 1"),
  c("Annotated aM-like cells", "Non-aM-like cells"),
  c("Consensus cluster 1", "Non-aM-like cells")
)

p8 <- ggplot(plot_marker_consensus, aes(x = Group, y = .data[[marker_gene]], fill = Group)) +
  geom_violin(trim = FALSE, scale = "width", linewidth = 0.5, alpha = 0.7) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.4) +
  stat_compare_means(
    comparisons = comparisons_consensus,
    method = "wilcox.test",
    label = "p.format",
    label.y = max(plot_marker_consensus[[marker_gene]], na.rm = TRUE) * 1.25,
    step.increase = 0.08,
    size = 4
  ) +
  scale_fill_manual(values = c(
    "Annotated aM-like cells" = "#D9485F",
    "Consensus cluster 1" = "#E9A4AE",
    "Non-aM-like cells" = "#D0D0D0"
  )) +
  labs(x = NULL, y = paste0(marker_gene, " expression level")) +
  theme_classic() +
  theme(legend.position = "right",
        axis.title.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 11, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"))
p8
ggsave("Fig6e.p_marker_consensus_C1.pdf", plot = p8, width = 6, height = 4, units = "in")


## =========================
## Figure S12e_2 ----
## =========================
marker_gene <- "PPBP"

sample_meta <- data[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(sample_name == sample_i)

cluster1_cells <- rare_obj[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(seurat_clusters == 1) %>%
  pull(cell_id)

expr_df <- FetchData(data, vars = marker_gene, cells = sample_meta$cell_id) %>%
  rownames_to_column("cell_id")

nrgn_df <- sample_meta %>%
  filter(all_cell_type == "NRGN+ cells") %>%
  dplyr::select(cell_id) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Annotated NRGN+ cells")

cluster1_df <- tibble(cell_id = cluster1_cells) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Louvain cluster 1")

non_nrgn_df <- sample_meta %>%
  filter(all_cell_type != "NRGN+ cells") %>%
  dplyr::select(cell_id) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Non-NRGN+ cells")

plot_marker <- bind_rows(nrgn_df, cluster1_df, non_nrgn_df) %>%
  mutate(Group = factor(Group, levels = c("Annotated NRGN+ cells",
                                          "Louvain cluster 1",
                                          "Non-NRGN+ cells")))

comparisons <- list(
  c("Annotated NRGN+ cells", "Louvain cluster 1"),
  c("Annotated NRGN+ cells", "Non-NRGN+ cells"),
  c("Louvain cluster 1", "Non-NRGN+ cells")
)

p9 <- ggplot(plot_marker, aes(x = Group, y = .data[[marker_gene]], fill = Group)) +
  geom_violin(trim = FALSE, scale = "width", linewidth = 0.5, alpha = 0.7) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.4) +
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.format",
    label.y = max(plot_marker[[marker_gene]], na.rm = TRUE) * 1.25,
    step.increase = 0.08,
    size = 4
  ) +
  scale_fill_manual(values = c(
    "Annotated NRGN+ cells" = "#E88C2F",
    "Louvain cluster 1" = "#F3C28D",
    "Non-NRGN+ cells" = "#D0D0D0"
  )) +
  labs(x = NULL, y = paste0(marker_gene, " expression level")) +
  theme_classic() +
  theme(legend.position = "right",
        axis.title.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 11, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"))
p9
ggsave(p9, filename = "FigS12e_2.p_marker_C1.pdf",width= 6, height= 4, units='in')


## =========================
## Figure 6e_2
## =========================
cluster2_cells <- rare_obj[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(as.character(consensus_cluster) == "2") %>%
  pull(cell_id)

cluster2_df <- tibble(cell_id = cluster2_cells) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Consensus cluster 2")

plot_marker_consensus <- bind_rows(nrgn_df, cluster2_df, non_nrgn_df) %>%
  mutate(Group = factor(Group, levels = c("Annotated NRGN+ cells",
                                          "Consensus cluster 2",
                                          "Non-NRGN+ cells")))

comparisons_consensus <- list(
  c("Annotated NRGN+ cells", "Consensus cluster 2"),
  c("Annotated NRGN+ cells", "Non-NRGN+ cells"),
  c("Consensus cluster 2", "Non-NRGN+ cells")
)

p10 <- ggplot(plot_marker_consensus, aes(x = Group, y = PPBP, fill = Group)) +
  geom_violin(trim = FALSE, scale = "width", linewidth = 0.5, alpha = 0.7) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.4) +
  stat_compare_means(
    comparisons = comparisons_consensus,
    method = "wilcox.test",
    label = "p.format",
    label.y = max(plot_marker_consensus$PPBP, na.rm = TRUE) * 1.25,
    step.increase = 0.08,
    size = 4
  ) +
  scale_fill_manual(values = c(
    "Annotated NRGN+ cells" = "#E88C2F",
    "Consensus cluster 2" = "#F3C28D",
    "Non-NRGN+ cells" = "#D0D0D0"
  )) +
  labs(x = NULL, y = "PPBP expression level") +
  theme_classic() +
  theme(legend.position = "right",
        axis.title.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 11, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"))
p10
ggsave("Fig6e.p_marker_consensus_C2.pdf", plot = p10, width = 6, height = 4, units = "in")


## =========================
## Figure S12e_3 ----
## =========================
marker_gene <- "COL2A1"

sample_meta <- data[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(sample_name == sample_i)

cluster3_cells <- rare_obj[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(seurat_clusters == 3) %>%
  pull(cell_id)

expr_df <- FetchData(data, vars = marker_gene, cells = sample_meta$cell_id) %>%
  rownames_to_column("cell_id")

chondrocyte_df <- sample_meta %>%
  filter(all_cell_type == "Chondrocyte") %>%
  dplyr::select(cell_id) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Annotated Chondrocyte")

cluster3_df <- tibble(cell_id = cluster3_cells) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Louvain cluster 3")

non_chondrocyte_df <- sample_meta %>%
  filter(all_cell_type != "Chondrocyte") %>%
  dplyr::select(cell_id) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Non-Chondrocyte")

plot_marker <- bind_rows(chondrocyte_df, cluster3_df, non_chondrocyte_df) %>%
  mutate(Group = factor(Group, levels = c("Annotated Chondrocyte",
                                          "Louvain cluster 3",
                                          "Non-Chondrocyte")))

comparisons <- list(
  c("Annotated Chondrocyte", "Louvain cluster 3"),
  c("Annotated Chondrocyte", "Non-Chondrocyte"),
  c("Louvain cluster 3", "Non-Chondrocyte")
)

p11 <- ggplot(plot_marker, aes(x = Group, y = .data[[marker_gene]], fill = Group)) +
  geom_violin(trim = FALSE, scale = "width", linewidth = 0.5, alpha = 0.7) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.4) +
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.format",
    label.y = max(plot_marker[[marker_gene]], na.rm = TRUE) * 1.25,
    step.increase = 0.08,
    size = 4
  ) +
  scale_fill_manual(values = c(
    "Annotated Chondrocyte" = "#9C6B3E",
    "Louvain cluster 3" = "#D8C1AB",
    "Non-Chondrocyte" = "#D0D0D0"
  )) +
  labs(x = NULL, y = paste0(marker_gene, " expression level")) +
  theme_classic() +
  theme(legend.position = "right",
        axis.title.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 11, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"))
    
p11
ggsave(p11, filename = "FigS12e_3.p_marker_C3.pdf",width= 6, height= 4, units='in')


## =========================
## Figure 6e_3
## =========================
cluster4_cells <- rare_obj[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(as.character(consensus_cluster) == "4") %>%
  pull(cell_id)

cluster4_df <- tibble(cell_id = cluster4_cells) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Consensus cluster 4")

plot_marker_consensus <- bind_rows(chondrocyte_df, cluster4_df, non_chondrocyte_df) %>%
  mutate(Group = factor(Group, levels = c("Annotated Chondrocyte",
                                          "Consensus cluster 4",
                                          "Non-Chondrocyte")))

comparisons_consensus <- list(
  c("Annotated Chondrocyte", "Consensus cluster 4"),
  c("Annotated Chondrocyte", "Non-Chondrocyte"),
  c("Consensus cluster 4", "Non-Chondrocyte")
)

p12 <- ggplot(plot_marker_consensus, aes(x = Group, y = COL2A1, fill = Group)) +
  geom_violin(trim = FALSE, scale = "width", linewidth = 0.5, alpha = 0.7) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.4) +
  stat_compare_means(
    comparisons = comparisons_consensus,
    method = "wilcox.test",
    label = "p.format",
    label.y = max(plot_marker_consensus$COL2A1, na.rm = TRUE) * 1.25,
    step.increase = 0.08,
    size = 4
  ) +
  scale_fill_manual(values = c(
    "Annotated Chondrocyte" = "#9C6B3E",
    "Consensus cluster 4" = "#D8C1AB",
    "Non-Chondrocyte" = "#D0D0D0"
  )) +
  labs(x = NULL, y = "COL2A1 expression level") +
  theme_classic() +
  theme(legend.position = "right",
        axis.title.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 11, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"))
p12
ggsave("Fig6e.COL2A1_consensus_C4.pdf", plot = p12, width = 6, height = 4, units = "in")


## =========================
## Figure S12e_4 ----
## =========================
marker_gene <- "S100B"

sample_meta <- data[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(sample_name == sample_i)

cluster4_cells <- rare_obj[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(seurat_clusters == 4) %>%
  pull(cell_id)

expr_df <- FetchData(data, vars = marker_gene, cells = sample_meta$cell_id) %>%
  rownames_to_column("cell_id")

schwann_df <- sample_meta %>%
  filter(all_cell_type == "Schwann") %>%
  dplyr::select(cell_id) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Annotated Schwann")

cluster4_df <- tibble(cell_id = cluster4_cells) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Louvain cluster 4")

non_schwann_df <- sample_meta %>%
  filter(all_cell_type != "Schwann") %>%
  dplyr::select(cell_id) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Non-Schwann")

plot_marker <- bind_rows(schwann_df, cluster4_df, non_schwann_df) %>%
  mutate(Group = factor(Group, levels = c("Annotated Schwann",
                                          "Louvain cluster 4",
                                          "Non-Schwann")))

comparisons <- list(
  c("Annotated Schwann", "Louvain cluster 4"),
  c("Annotated Schwann", "Non-Schwann"),
  c("Louvain cluster 4", "Non-Schwann")
)

p13 <- ggplot(plot_marker, aes(x = Group, y = .data[[marker_gene]], fill = Group)) +
  geom_violin(trim = FALSE, scale = "width", linewidth = 0.5, alpha = 0.7) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.4) +
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.format",
    label.y = max(plot_marker[[marker_gene]], na.rm = TRUE) * 1.25,
    step.increase = 0.08,
    size = 4
  ) +
  scale_fill_manual(values = c(
    "Annotated Schwann" = "#7E57C2",
    "Louvain cluster 4" = "#CBBCE8",
    "Non-Schwann" = "#D0D0D0"
  )) +
  labs(x = NULL, y = paste0(marker_gene, " expression level")) +
  theme_classic() +
  theme(
    legend.position = "right",
    axis.title.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.text.y = element_text(size = 10, color = "black")
  )

p13
ggsave(p13, filename = "FigS12e_4.p_marker_C4.pdf",width= 6, height= 4, units='in')


## =========================
## Figure 6e_4
## =========================
consensus3_cells <- rare_obj[[]] %>%
  rownames_to_column("cell_id") %>%
  filter(as.character(consensus_cluster) == "3") %>%
  pull(cell_id)

consensus3_df <- tibble(cell_id = consensus3_cells) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Consensus cluster 3")

plot_marker_consensus <- bind_rows(schwann_df, consensus3_df, non_schwann_df) %>%
  mutate(Group = factor(Group, levels = c("Annotated Schwann",
                                          "Consensus cluster 3",
                                          "Non-Schwann")))

comparisons_consensus <- list(
  c("Annotated Schwann", "Consensus cluster 3"),
  c("Annotated Schwann", "Non-Schwann"),
  c("Consensus cluster 3", "Non-Schwann")
)

p14 <- ggplot(plot_marker_consensus, aes(x = Group, y = S100B, fill = Group)) +
  geom_violin(trim = FALSE, scale = "width", linewidth = 0.5, alpha = 0.7) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.4) +
  stat_compare_means(
    comparisons = comparisons_consensus,
    method = "wilcox.test",
    label = "p.format",
    label.y = max(plot_marker_consensus$S100B, na.rm = TRUE) * 1.25,
    step.increase = 0.08,
    size = 4
  ) +
  scale_fill_manual(values = c(
    "Annotated Schwann" = "#7E57C2",
    "Consensus cluster 3" = "#CBBCE8",
    "Non-Schwann" = "#D0D0D0"
  )) +
  labs(x = NULL, y = "S100B expression level") +
  theme_classic() +
  theme(legend.position = "right",
        axis.title.y = element_text(size = 12, color = "black"),
        axis.text.x = element_text(size = 11, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"))

p14
ggsave("Fig6e.S100B_consensus_C3.pdf", plot = p14, width = 6, height = 4, units = "in")


## =========================
## Figure S12e_5 ----
## =========================
marker_gene <- "PPBP"

sample_meta <- data[[]] %>%
  as.data.frame() %>%
  rownames_to_column("cell_id") %>%
  filter(sample_name == sample_i)

cluster5_cells <- rare_obj[[]] %>%
  as.data.frame() %>%
  rownames_to_column("cell_id") %>%
  filter(seurat_clusters == 5) %>%
  pull(cell_id)

expr_df <- FetchData(data, vars = marker_gene, cells = sample_meta$cell_id) %>%
  rownames_to_column("cell_id")

nrgn_df <- sample_meta %>%
  filter(all_cell_type == "NRGN+ cells") %>%
  dplyr::select(cell_id) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Annotated NRGN+ cells")

cluster5_df <- tibble(cell_id = cluster5_cells) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Louvain cluster 5")

non_nrgn_df <- sample_meta %>%
  filter(all_cell_type != "NRGN+ cells") %>%
  dplyr::select(cell_id) %>%
  left_join(expr_df, by = "cell_id") %>%
  mutate(Group = "Non-NRGN+ cells")

plot_marker <- bind_rows(nrgn_df, cluster5_df, non_nrgn_df) %>%
  mutate(Group = factor(Group, levels = c("Annotated NRGN+ cells",
                                          "Louvain cluster 5",
                                          "Non-NRGN+ cells")))

comparisons <- list(
  c("Annotated NRGN+ cells", "Louvain cluster 5"),
  c("Annotated NRGN+ cells", "Non-NRGN+ cells"),
  c("Louvain cluster 5", "Non-NRGN+ cells")
)

p15 <- ggplot(plot_marker, aes(x = Group, y = .data[[marker_gene]], fill = Group)) +
  geom_violin(trim = FALSE, scale = "width", linewidth = 0.5, alpha = 0.7) +
  geom_boxplot(width = 0.2, outlier.shape = NA, linewidth = 0.4) +
  stat_compare_means(
    comparisons = comparisons,
    method = "wilcox.test",
    label = "p.format",
    label.y = max(plot_marker[[marker_gene]], na.rm = TRUE) * 1.25,
    step.increase = 0.08,
    size = 4
  ) +
  scale_fill_manual(values = c(
    "Annotated NRGN+ cells" = "#E88C2F",
    "Louvain cluster 5" = "#F3C28D",
    "Non-NRGN+ cells" = "#D0D0D0"
  )) +
  labs(x = NULL, y = paste0(marker_gene, " expression level")) +
  theme_classic() +
  theme(
    legend.position = "right",
    axis.title.y = element_text(size = 12, color = "black"),
    axis.text.x = element_text(size = 11, color = "black"),
    axis.text.y = element_text(size = 10, color = "black")
  )

p15
ggsave(p15, filename = "FigS12e_5.p_marker_C5.pdf",width= 6, height= 4, units='in')


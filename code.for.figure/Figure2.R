## =========================
## Figure_2
## =========================
setwd("/home/jinxiuyuan/Proj_scCellFishing/paper/section2/figure")

library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(grid)

load("/home/jinxiuyuan/Proj_scCellFishing/output/benchmarking.result.13method.RData")

Methodcolor <- c("aKNNO"            = "#9E2A2B",
                 "CellSIUS"         = "#E8768A",
                 "CIARA"            = "#C96E2D",
                 "EDGE"             = "#F39C45",
                 "GiniClust3"       = "#EFCB68",
                 "RaceID2"          = "#3A9D54",
                 "RaceID3"          = "#A8D8A2",
                 "RareQ"            = "#7B43A6",
                 "SCA"              = "#C8A6E3",
                 "scCAD"            = "#1C4E73",
                 "SCISSORS"         = "#8EC9E6",
                 "Seurat (Leiden)"  = "#595959",
                 "Seurat (Louvain)" = "#B3B3B3")

data <- data %>%
  mutate(Method = dplyr::recode(Method,
                                "Seurat_Leiden_res0.8"  = "Seurat (Leiden)",
                                "Seurat_Louvain_res0.8" = "Seurat (Louvain)"))
## =========================
## Figure 2a ----
## =========================
relative_F1 <- data %>%
  group_by(Scenario, Repeat) %>%
  mutate(
    dataset_median_F1 = median(F1, na.rm = TRUE),
    relative_delta_F1 = F1 - dataset_median_F1
  ) %>%
  ungroup()


benchmark_global <- relative_F1 %>%
  group_by(Method,Scenario,SampleID,Celltype,Cellname,PrecRare,PrecRare_num) %>%
  dplyr::summarise(
    relative_delta_F1 = median(relative_delta_F1, na.rm = TRUE),
    F1 = median(F1, na.rm = TRUE),
    precision = median(precision, na.rm = TRUE),
    recall = median(recall, na.rm = TRUE),
    .groups = "drop"
  )


method_order_rel <- benchmark_global %>%
  group_by(Method) %>%
  dplyr::summarise(
    median_relative_delta_F1 = median(relative_delta_F1, na.rm = TRUE),
    .groups="drop"
  ) %>%
  arrange(desc(median_relative_delta_F1)) %>%
  pull(Method)


benchmark_global <- benchmark_global %>%
  mutate(Method = factor(Method, levels = method_order_rel))


scenario_meta <- benchmark_global %>%
  distinct(Scenario, SampleID, Cellname, PrecRare, PrecRare_num) %>%
  arrange(PrecRare_num, SampleID, Cellname)

scenario_order <- scenario_meta$Scenario

delta_mat <- benchmark_global %>%
  dplyr::select(Method, Scenario, relative_delta_F1) %>%
  pivot_wider(names_from = Scenario, values_from = relative_delta_F1) %>%
  tibble::column_to_rownames("Method") %>%
  as.matrix()

delta_mat <- delta_mat[intersect(method_order_rel, rownames(delta_mat)),scenario_order]

col_group <- scenario_meta$PrecRare
dataset_group <- scenario_meta$SampleID

prop_levels <- unique(col_group)
dataset_levels <- unique(dataset_group)

ha <- HeatmapAnnotation(
  Dataset = dataset_group,
  Proportion = col_group,
  col = list(Dataset = structure(colorRampPalette(RColorBrewer::brewer.pal(8, "Set1"))(length(dataset_levels)),
                                 names = dataset_levels),
             Proportion = structure(RColorBrewer::brewer.pal(length(prop_levels), "Set3"),
                                    names = prop_levels)),
  annotation_name_gp = grid::gpar(fontsize = 9),
  simple_anno_size = unit(0.35, "cm"),
  gap = unit(1, "mm"))

lim <- quantile(abs(delta_mat), 0.95, na.rm = TRUE)

median_delta <- apply(delta_mat, 1, median, na.rm = TRUE)

method_order_delta <- names(sort(median_delta,decreasing = TRUE))
delta_mat    <- delta_mat[method_order_delta,]
median_delta <- median_delta[method_order_delta]


relative_F1_scenario <- relative_F1 %>%
  group_by(Scenario,SampleID,Celltype,Cellname,PrecRare,PrecRare_num,Method) %>%
  summarise(deltaF1 = median(relative_delta_F1, na.rm = TRUE),
            .groups = "drop")

method_order <- rev(method_order_delta)

df <- relative_F1_scenario

df$Method <- factor(df$Method, levels = method_order)

pairwise_adjacent <- data.frame()
for(i in 1:(length(method_order)-1)){
  
  m1 <- method_order[i]
  m2 <- method_order[i+1]
  
  tmp <- df %>%
    filter(Method %in% c(m1, m2)) %>%
    dplyr::select(Scenario, Method, deltaF1) %>%
    pivot_wider(
      names_from = Method,
      values_from = deltaF1
    )
  
  wt <- wilcox.test(
    tmp[[m1]],
    tmp[[m2]],
    paired = TRUE
  )
  
  pairwise_adjacent <- rbind(
    pairwise_adjacent,
    data.frame(
      group1 = m1,
      group2 = m2,
      p = wt$p.value
    )
  )
}

pairwise_adjacent$p.adj <- p.adjust(pairwise_adjacent$p, method = "BH")
pairwise_adjacent$label <- case_when(
  pairwise_adjacent$p < 0.001 ~ "***",
  pairwise_adjacent$p < 0.01  ~ "**",
  pairwise_adjacent$p < 0.05  ~ "*",
  TRUE                        ~ "ns"
)

method_p_label <- rep("-", length(method_order_delta))
names(method_p_label) <- method_order_delta

for(i in 2:length(method_order_delta)){
  
  m1 <- method_order_delta[i-1]
  m2 <- method_order_delta[i]
  
  tmp <- pairwise_adjacent %>%
    filter(
      (group1 == m1 & group2 == m2) |
        (group1 == m2 & group2 == m1)
    )
  
  if(nrow(tmp) > 0){
    method_p_label[m2] <- tmp$label
  }
}


right_anno <- rowAnnotation(
  
  "Median ΔF1" = anno_points(
    median_delta,
    pch = 18,
    size = unit(4, "mm"),
    gp = gpar(col = "#8B0000"),
    axis = TRUE
  ),
  
  "Adjacent\ncomparison" = anno_text(
    method_p_label,
    gp = gpar(fontsize = 10),
    just = "left"
  ),
  
  width = unit(3.5, "cm")
)

pdf("Fig2a.heatmap.deltaF1.sig.pdf", width = 12, height = 6)
Heatmap(delta_mat,
        name = "ssr-F1",
        #rect_gp = grid::gpar(col = "white", lwd = 0.05),
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_column_names = FALSE,
        column_split = col_group,
        column_gap = unit(3, "mm"),
        bottom_annotation = ha,
        right_annotation = right_anno,
        row_names_side = "left",
        row_names_gp = grid::gpar(fontsize = 10),
        row_names_max_width = unit(10, "cm"),
        col = colorRamp2(c(-lim, 0, lim), c("#2166AC", "white", "#B2182B")))
dev.off()


## =========================
## Figure S2 ----
## =========================
plot_deltaF1_box <- function(prop){
  
  df <- relative_F1_scenario %>% filter(PrecRare == prop)
  
  method_order <- df %>%
    group_by(Method) %>%
    dplyr::summarise(
      median_delta = median(deltaF1, na.rm = TRUE),
      mean_delta   = mean(deltaF1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(median_delta,mean_delta) %>%
    pull(Method)
  
  df$Method <- factor(df$Method, levels = method_order)
  
  p <- ggplot(df, aes(Method, deltaF1, fill = Method)) +
    geom_boxplot(width = 0.7, outlier.size = 0.3) +
    stat_summary(fun = median,geom = "point",shape = 18,size = 3,colour = "red") +
    geom_hline(yintercept = 0,linetype = 2,colour = "grey50") +
    coord_flip() +
    scale_fill_manual(values = Methodcolor) +
    theme_classic(base_size = 13) +
    theme(legend.position = "none",
          axis.text = element_text(size = 12, color = "black"),
          axis.title.x = element_text(size = 14, color = "black"),
          axis.title.y = element_blank()) +
    labs(title = paste("Rare-cell proportion =", prop),
         y = "ssr-F1 score")
  
  return(p)
}


p1 <- plot_deltaF1_box("0.125%")
p1
ggsave(p1, filename = "FigS2a.boxplot.0.125.pdf",width= 5, height= 5, units='in')

p2 <- plot_deltaF1_box("0.25%")
p2
ggsave(p2, filename = "FigS2b.boxplot.0.25.pdf",width= 5, height= 5, units='in')

p3 <- plot_deltaF1_box("0.5%")
p3
ggsave(p3, filename = "FigS2c.boxplot.0.5.pdf",width= 5, height= 5, units='in')

p4 <- plot_deltaF1_box("1%")
p4
ggsave(p4, filename = "FigS2d.boxplot.1.pdf",width= 5, height= 5, units='in')

p5 <- plot_deltaF1_box("2%")
p5
ggsave(p5, filename = "FigS2e.boxplot.2.pdf",width= 5, height= 5, units='in')

p6 <- plot_deltaF1_box("3%")
p6
ggsave(p6, filename = "FigS2f.boxplot.3.pdf",width= 5, height= 5, units='in')

p7 <- plot_deltaF1_box("4%")
p7
ggsave(p7, filename = "FigS2g.boxplot.4.pdf",width= 5, height= 5, units='in')

p8 <- plot_deltaF1_box("5%")
p8
ggsave(p8, filename = "FigS2h.boxplot.5.pdf",width= 5, height= 5, units='in')


## =========================
## Figure S2 ----
## =========================
relative_F1_scenario <- relative_F1_scenario %>%
  mutate(Species = ifelse(grepl("^Mouse", SampleID), "Mouse", "Human"))

plot_deltaF1_species <- function(species){
  
  df <- relative_F1_scenario %>% filter(Species == species)
  
  method_order <- df %>%
    group_by(Method) %>%
    dplyr::summarise(
      median_delta = median(deltaF1, na.rm = TRUE),
      mean_delta   = mean(deltaF1, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    arrange(median_delta,mean_delta) %>%
    pull(Method)
  
  df$Method <- factor(df$Method, levels = method_order)
  
  ggplot(df, aes(Method, deltaF1, fill = Method)) +
    geom_boxplot(width = 0.7, outlier.size = 0.3) +
    stat_summary(fun = median,geom = "point",shape = 18,size = 3,colour = "red") +
    geom_hline(yintercept = 0,linetype = 2,colour = "grey50") +
    coord_flip() +
    scale_fill_manual(values = Methodcolor) +
    theme_classic(base_size = 13) +
    theme(legend.position = "none",
          axis.text = element_text(size = 12, colour = "black"),
          axis.title.x = element_text(size = 14),
          axis.title.y = element_blank()) +
    labs(title = species, y = "ssr-F1 score")
}


p9 <- plot_deltaF1_species("Human")
p9
ggsave(p9, filename = "FigS2i.boxplot.human.pdf",width= 5, height= 5, units='in')

p10 <- plot_deltaF1_species("Mouse")
p10
ggsave(p10, filename = "FigS2j.boxplot.mouse.pdf",width= 5, height= 5, units='in')


## =========================
## Figure S3 ----
## =========================
relative_F1_scenario <- relative_F1_scenario %>%
  mutate(Tissue = case_when(SampleID == "PBMC3k" ~ "PBMC",
                            TRUE ~ sub("^(Human|Mouse) +", "", SampleID)))

plot_deltaF1_tissue <- function(tissue) {
  df <- relative_F1_scenario %>%
    filter(Tissue == .env$tissue, is.finite(deltaF1))
  
  method_order <- df %>%
    group_by(Method) %>%
    summarise(median_delta = median(deltaF1),
              mean_delta = mean(deltaF1), .groups = "drop") %>%
    arrange(median_delta, mean_delta, Method) %>%
    pull(Method)
  
  df$Method <- factor(df$Method, levels = method_order)
  
  ggplot(df, aes(Method, deltaF1, fill = Method)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_boxplot(width = 0.7, outlier.size = 0.3) +
    stat_summary(fun = median, geom = "point", shape = 18, size = 3, colour = "red") +
    coord_flip() +
    scale_fill_manual(values = Methodcolor) +
    labs(title = tissue, x = NULL, y = "ssr-F1 score") +
    theme_classic(base_size = 13) +
    theme(legend.position = "none",
          axis.text = element_text(size = 12, colour = "black"),
          axis.title.x = element_text(size = 14))
}

p11 <- plot_deltaF1_tissue("Bladder")
p11
ggsave("FigS3a.boxplot.tissue.Bladder.pdf", plot = p11, width = 5, height = 5, units = "in")

p12 <- plot_deltaF1_tissue("Breast")
p12
ggsave("FigS3b.boxplot.tissue.Breast.pdf", plot = p12, width = 5, height = 5, units = "in")

p13 <- plot_deltaF1_tissue("Fallopian")
p13
ggsave("FigS3c.boxplot.tissue.Fallopian.pdf", plot = p13, width = 5, height = 5, units = "in")

p14 <- plot_deltaF1_tissue("Heart")
p14
ggsave("FigS3d.boxplot.tissue.Heart.pdf", plot = p14, width = 5, height = 5, units = "in")

p15 <- plot_deltaF1_tissue("Intestinal")
p15
ggsave("FigS3e.boxplot.tissue.Intestinal.pdf", plot = p15, width = 5, height = 5, units = "in")

p16 <- plot_deltaF1_tissue("Kidney")
p16
ggsave("FigS3f.boxplot.tissue.Kidney.pdf", plot = p16, width = 5, height = 5, units = "in")

p17 <- plot_deltaF1_tissue("Liver")
p17
ggsave("FigS3g.boxplot.tissue.Liver.pdf", plot = p17, width = 5, height = 5, units = "in")

p18 <- plot_deltaF1_tissue("Lung")
p18
ggsave("FigS3h.boxplot.tissue.Lung.pdf", plot = p18, width = 5, height = 5, units = "in")

p19 <- plot_deltaF1_tissue("Ovary")
p19
ggsave("FigS3i.boxplot.tissue.Ovary.pdf", plot = p19, width = 5, height = 5, units = "in")

p20 <- plot_deltaF1_tissue("Prostate")
p20
ggsave("FigS3j.boxplot.tissue.Prostate.pdf", plot = p20, width = 5, height = 5, units = "in")

p21 <- plot_deltaF1_tissue("Spleen")
p21
ggsave("FigS3k.boxplot.tissue.Spleen.pdf", plot = p21, width = 5, height = 5, units = "in")

p22 <- plot_deltaF1_tissue("Uterus")
p22
ggsave("FigS3l.boxplot.tissue.Uterus.pdf", plot = p22, width = 5, height = 5, units = "in")

p23 <- plot_deltaF1_tissue("PBMC")
p23
ggsave("FigS3m.boxplot.tissue.PBMC.pdf", plot = p23, width = 5, height = 5, units = "in")


## =========================
## Figure S2 ----
## =========================
relative_F1_scenario <- relative_F1_scenario %>%
  mutate(Protocol = case_when(
    SampleID %in% c("IntestinalCellAtlas", "Human Intestinal") ~ "10x5'",
    SampleID %in% c("MouseKidneyCellAtlas", "Mouse Kidney")    ~ "sNuc-DropSeq",
    TRUE ~ "10x3'"))

plot_deltaF1_protocol <- function(protocol) {
  df <- relative_F1_scenario %>%
    filter(Protocol == .env$protocol, is.finite(deltaF1))
  
  method_order <- df %>%
    group_by(Method) %>%
    summarise(median_delta = median(deltaF1),
              mean_delta = mean(deltaF1), .groups = "drop") %>%
    arrange(median_delta, mean_delta, Method) %>%
    pull(Method)
  
  df$Method <- factor(df$Method, levels = method_order)
  
  ggplot(df, aes(Method, deltaF1, fill = Method)) +
    geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
    geom_boxplot(width = 0.7, outlier.size = 0.3) +
    stat_summary(fun = median, geom = "point", shape = 18, size = 3, colour = "red") +
    coord_flip() +
    scale_fill_manual(values = Methodcolor) +
    labs(title = protocol, x = NULL, y = "ssr-F1 score") +
    theme_classic(base_size = 13) +
    theme(legend.position = "none",
          axis.text = element_text(size = 12, colour = "black"),
          axis.title.x = element_text(size = 14))
}

p24 <- plot_deltaF1_protocol("10x3'")
p24
ggsave("FigS2l.boxplot.protocol.10x3prime.pdf", plot = p24, width = 5, height = 5, units = "in")

p25 <- plot_deltaF1_protocol("10x5'")
p25
ggsave("FigS2m.boxplot.protocol.10x5prime.pdf", plot = p25, width = 5, height = 5, units = "in")

p26 <- plot_deltaF1_protocol("sNuc-DropSeq")
p26
ggsave("FigS2n.boxplot.protocol.sNuc-DropSeq.pdf", plot = p26, width = 5, height = 5, units = "in")


## =========================
## Figure 2b ----
## =========================
overall_rank <- relative_F1_scenario %>%
  group_by(Method) %>%
  summarise(
    median_delta = median(deltaF1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(median_delta)) %>%
  mutate(OverallRank = row_number())


rank_by_prop <- relative_F1_scenario %>%
  group_by(PrecRare, Method) %>%
  summarise(
    median_delta = median(deltaF1, na.rm = TRUE),
    mean_delta   = mean(deltaF1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(PrecRare) %>%
  arrange(
    desc(median_delta),
    desc(mean_delta),
    .by_group = TRUE
  ) %>%
  mutate(Rank = row_number()) %>%
  ungroup()


rank_overall <- overall_rank %>%
  transmute(
    Method,
    Rank = OverallRank,
    Group = "Overall"
  )

rank_prop <- rank_by_prop %>%
  transmute(
    Method,
    Rank,
    Group = PrecRare
  )

rank_all <- bind_rows(rank_overall, rank_prop)

rank_matrix <- rank_all %>%
  dplyr::select(Method, Group, Rank) %>%
  pivot_wider(
    names_from = Group,
    values_from = Rank
  ) %>%
  tibble::column_to_rownames("Method") %>%
  as.matrix()

rank_matrix <- rank_matrix[, c("Overall","0.125%","0.25%","0.5%","1%","2%","3%","4%","5%")]
cor_mat <- cor(rank_matrix, method = "spearman")

cor_plot <- cor_mat
cor_plot[upper.tri(cor_plot)] <- NA

pdf("Fig2b.heatmap.prop.corr.pdf", width = 7, height = 5)
Heatmap(cor_plot,
        name = "Spearman correlation coefficient (\u03c1)",
        na_col = "white",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        rect_gp = gpar(col = "white"),
        row_names_side = "left",
        column_names_side = "bottom",
        column_names_rot = 45,
        col = colorRamp2(
          c(0, 1),
          c("white", "#B2182B")
        ),
        cell_fun = function(j, i, x, y, width, height, fill) {
          if (!is.na(cor_plot[i, j])) {
            grid.text(
              sprintf("%.2f", cor_plot[i, j]),
              x, y,
              gp = gpar(fontsize = 9)
            )
          }
        }
)
dev.off()


## =========================
## Figure S2k ----
## =========================
overall_rank <- relative_F1_scenario %>%
  group_by(Method) %>%
  summarise(
    median_delta = median(deltaF1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(median_delta)) %>%
  mutate(OverallRank = row_number())


rank_human <- relative_F1_scenario %>%
  filter(!startsWith(SampleID, "Mouse")) %>%
  group_by(Method) %>%
  summarise(
    median_delta = median(deltaF1, na.rm = TRUE),
    mean_delta   = mean(deltaF1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(median_delta), desc(mean_delta)) %>%
  mutate(Rank = row_number()) %>%
  mutate(Group = "Human")


rank_mouse <- relative_F1_scenario %>%
  filter(startsWith(SampleID, "Mouse")) %>%
  group_by(Method) %>%
  summarise(
    median_delta = median(deltaF1, na.rm = TRUE),
    mean_delta   = mean(deltaF1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(median_delta), desc(mean_delta)) %>%
  mutate(Rank = row_number()) %>%
  mutate(Group = "Mouse")

rank_overall <- overall_rank %>%
  dplyr::transmute(
    Method,
    Rank = OverallRank,
    Group = "Overall"
  )

rank_all <- bind_rows(
  rank_overall,
  rank_human %>% dplyr::select(Method, Rank, Group),
  rank_mouse %>% dplyr::select(Method, Rank, Group)
)

rank_matrix <- rank_all %>%
  dplyr::select(Method, Group, Rank) %>%
  pivot_wider(
    names_from = Group,
    values_from = Rank
  ) %>%
  tibble::column_to_rownames("Method") %>%
  as.matrix()

rank_matrix <- rank_matrix[, c("Overall","Human","Mouse")]
cor_mat <- cor(rank_matrix, method = "spearman")

cor_plot <- cor_mat
cor_plot[upper.tri(cor_plot)] <- NA

pdf("FigS2k.heatmap.species.corr.pdf", width = 6, height = 4)
Heatmap(cor_plot,
        name = "Spearman correlation coefficient (\u03c1)",
        na_col = "white",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        rect_gp = gpar(col = "white"),     
        row_names_side = "left",
        column_names_side = "bottom",
        column_names_rot = 45,
        col = colorRamp2(
          c(0, 1),
          c("white", "#B2182B")
        ),
        cell_fun = function(j,i,x,y,width,height,fill){
          if(!is.na(cor_plot[i,j])){
            grid.text(
              sprintf("%.2f", cor_plot[i,j]),
              x, y,
              gp = gpar(fontsize = 9)
            )
          }
        }
)
dev.off()


## =========================
## Figure S3 ----
## =========================
rank_by_tissue <- relative_F1_scenario %>%
  group_by(Tissue, Method) %>%
  summarise(
    median_delta = median(deltaF1, na.rm = TRUE),
    mean_delta   = mean(deltaF1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(is.finite(median_delta)) %>%
  group_by(Tissue) %>%
  arrange(desc(median_delta), desc(mean_delta), .by_group = TRUE) %>%
  mutate(Rank = row_number()) %>%
  ungroup()

rank_tissue <- rank_by_tissue %>%
  transmute(Method, Rank, Group = Tissue)

rank_all <- bind_rows(rank_overall, rank_tissue)

rank_matrix <- rank_all %>%
  dplyr::select(Method, Group, Rank) %>%
  pivot_wider(names_from = Group, values_from = Rank) %>%
  tibble::column_to_rownames("Method") %>%
  as.matrix()

rank_matrix <- rank_matrix[, c("Overall", "Bladder", "Breast", "Fallopian",
                               "Heart", "Intestinal", "Kidney", "Liver", "Lung",
                               "Ovary", "Prostate", "Spleen", "Uterus", "PBMC")]

cor_mat <- cor(rank_matrix, method = "spearman")

cor_plot <- cor_mat
cor_plot[upper.tri(cor_plot)] <- NA

pdf("FigS3n.heatmap.tissue.corr.pdf", width = 9, height = 7)
Heatmap(
  cor_plot,
  name = "Spearman correlation coefficient (\u03c1)",
  na_col = "white",
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  rect_gp = grid::gpar(col = "white"),
  row_names_side = "left",
  column_names_side = "bottom",
  column_names_rot = 45,
  col = colorRamp2(c(0, 1), c("white", "#B2182B")),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (!is.na(cor_plot[i, j])) {
      grid::grid.text(sprintf("%.2f", cor_plot[i, j]), x, y,
                      gp = grid::gpar(fontsize = 8))
    }
  }
)
dev.off()


## =========================
## Figure S2 ----
## =========================
rank_by_protocol <- relative_F1_scenario %>%
  filter(is.finite(deltaF1)) %>%
  group_by(Protocol, Method) %>%
  summarise(median_delta = median(deltaF1),
            mean_delta = mean(deltaF1), .groups = "drop") %>%
  group_by(Protocol) %>%
  arrange(desc(median_delta), desc(mean_delta), Method, .by_group = TRUE) %>%
  mutate(Rank = row_number()) %>%
  ungroup() %>%
  transmute(Method, Group = Protocol, Rank)

rank_matrix_protocol <- bind_rows(rank_overall, rank_by_protocol) %>%
  pivot_wider(names_from = Group, values_from = Rank) %>%
  tibble::column_to_rownames("Method") %>%
  as.matrix()

group_order <- c("Overall", "10x5'", "10x3'", "sNuc-DropSeq")
rank_matrix_protocol <- rank_matrix_protocol[, group_order, drop = FALSE]

cor_protocol <- cor(rank_matrix_protocol, method = "spearman")
cor_protocol[upper.tri(cor_protocol)] <- NA_real_

pdf("FigS2o.heatmap.protocol.corr.pdf", width = 5.5, height = 3.5)
Heatmap(
  cor_protocol,
  name = "Spearman correlation coefficient (\u03c1)",
  na_col = "white",
  cluster_rows = FALSE, cluster_columns = FALSE,
  rect_gp = grid::gpar(col = "white"),
  row_names_side = "left", column_names_side = "bottom",
  column_names_rot = 45,
  col = colorRamp2(c(0, 1), c("white", "#B2182B")),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (!is.na(cor_protocol[i, j])) {
      grid::grid.text(sprintf("%.2f", cor_protocol[i, j]), x, y,
                      gp = grid::gpar(fontsize = 10))
    }
  }
)
dev.off()


## =========================
## Figure 2c ----
## =========================
method_order_rel <- benchmark_global %>%
  group_by(Method) %>%
  dplyr::summarise(
    median_relative_delta_F1 =
      median(relative_delta_F1, na.rm = TRUE),
    .groups="drop"
  ) %>%
  arrange(desc(median_relative_delta_F1)) %>%
  pull(Method)


benchmark_global <- benchmark_global %>%
  mutate(Method = factor(Method, levels = method_order_rel))

scenario_meta <- benchmark_global %>%
  distinct(Scenario, SampleID, Cellname, PrecRare, PrecRare_num) %>%
  arrange(PrecRare_num, SampleID, Cellname)

scenario_order <- scenario_meta$Scenario

delta_mat <- benchmark_global %>%
  dplyr::select(Method, Scenario, relative_delta_F1) %>%
  pivot_wider(names_from = Scenario, values_from = relative_delta_F1) %>%
  tibble::column_to_rownames("Method") %>%
  as.matrix()

delta_mat <- delta_mat[intersect(method_order_rel, rownames(delta_mat)),scenario_order]

delta_dist <- dist(delta_mat, method = "euclidean")
delta_hc  <- hclust(delta_dist, method = "ward.D2")

pdf("Fig2c.cluster.deltaF1.pdf", width = 7, height = 4)
plot(delta_hc,
     main = "",
     xlab = "",
     sub = "",
     cex = 0.8)
dev.off()


## =========================
## Figure S4 ----
## =========================
prop_levels <- unique(benchmark_global$PrecRare)

delta_hc_list <- list()
for(prop in prop_levels){
  
  delta_prop <- benchmark_global %>%
    filter(PrecRare == prop) %>%
    dplyr::select(Method, Scenario, relative_delta_F1) %>%
    pivot_wider(
      names_from = Scenario,
      values_from = relative_delta_F1
    ) %>%
    column_to_rownames("Method") %>%
    as.matrix()
  
  delta_dist_prop <- dist(delta_prop, method = "euclidean")
  
  hc <- hclust(delta_dist_prop, method = "ward.D2")
  
  delta_hc_list[[prop]] <- hc
}

pdf("FigS4.cluster.deltaF1.prop.pdf", width = 10, height = 7)
par(mfrow = c(3,3), mar = c(4,4,3,1))
for(prop in names(delta_hc_list)){
  
  plot(delta_hc_list[[prop]],
       main=paste0("Rare-cell proportion: ", prop),
       xlab="",
       sub="",
       cex=0.8)
}
dev.off()


## =========================
## Figure S1a ----
## =========================
set.seed(123)
B <- 5000L

score_wide <- relative_F1_scenario %>%
  dplyr::select(SampleID, Scenario, Method, deltaF1) %>%
  pivot_wider(names_from = Method, values_from = deltaF1)

methods   <- setdiff(names(score_wide), c("SampleID", "Scenario"))
score_mat <- as.matrix(score_wide[, methods])
rows_by_dataset <- split(seq_len(nrow(score_wide)), score_wide$SampleID)
n_datasets <- length(rows_by_dataset)


observed <- apply(score_mat, 2, median, na.rm = TRUE)

boot_scores <- replicate(B, {
  draw <- sample.int(n_datasets, size = n_datasets, replace = TRUE)
  rows <- unlist(rows_by_dataset[draw], use.names = FALSE)
  apply(score_mat[rows, , drop = FALSE], 2, median, na.rm = TRUE)
})


method_ci <- t(apply(boot_scores, 1, quantile,
                     probs = c(0.025, 0.975), na.rm = TRUE, names = FALSE))

bootstrap_methods <- tibble(
  Method = methods,
  median_ssrF1 = unname(observed[methods]),
  CI_low = method_ci[methods, 1],
  CI_high = method_ci[methods, 2]
) %>%
  arrange(desc(median_ssrF1))



plot_methods <- bootstrap_methods %>%
  arrange(median_ssrF1) %>%
  mutate(Method = factor(Method, levels = Method))

p1 <- ggplot(plot_methods, aes(x = median_ssrF1, y = Method)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey55") +
  geom_segment(aes(x = CI_low, xend = CI_high, yend = Method),
               linewidth = 0.7, colour = "grey35") +
  geom_point(aes(fill = Method), shape = 21, size = 3.4, colour = "black") +
  scale_fill_manual(values = Methodcolor) +
  labs(x = "Median ssr-F1 score (95% CI)", y = NULL) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none", axis.text = element_text(colour = "black"))
p1
ggsave("FigS1a.bootstrap.median.ssrF1.pdf", plot = p1, width = 5, height = 5, units = "in")


## =========================
## Figure S1b ----
## =========================
rank_methods <- function(df) {
  df %>%
    filter(is.finite(deltaF1)) %>%
    group_by(Method) %>%
    summarise(median_delta = median(deltaF1), .groups = "drop") %>%
    arrange(desc(median_delta), Method) %>%
    mutate(Rank = row_number())
}

overall_rank <- rank_methods(relative_F1_scenario) %>%
  transmute(Method, OverallRank = Rank)

sample_ids <- unique(relative_F1_scenario$SampleID)

lodo_results <- bind_rows(lapply(sample_ids, function(id) {
  relative_F1_scenario %>%
    filter(SampleID != .env$id) %>%
    rank_methods() %>%
    mutate(Excluded_dataset = id)
})) %>%
  left_join(overall_rank, by = "Method") %>%
  mutate(Rank_change = Rank - OverallRank) %>%
  dplyr::select(Excluded_dataset, Method, OverallRank, Rank, Rank_change)

lodo_method_order <- lodo_results %>%
  distinct(Method, OverallRank) %>%
  arrange(OverallRank) %>%
  pull(Method)

plot_lodo <- lodo_results %>%
  mutate(Method = factor(Method, levels = rev(lodo_method_order)))

p2 <- ggplot(plot_lodo, aes(x = Excluded_dataset, y = Method)) +
  geom_tile(aes(fill = Rank_change), colour = "grey85", linewidth = 0.25) +
  geom_text(aes(label = Rank), size = 3) +
  scale_fill_gradient2(
    low = "#80B1D3", mid = "white", high = "#E69A8D",
    midpoint = 0, name = "Rank change"
  ) +
  scale_x_discrete(position = "bottom") +
  labs(x = "Excluded original dataset", y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(colour = "black"),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "right")

p2
ggsave("FigS1b.LODO.method.rank.heatmap.pdf", plot = p2, width = 10, height = 5.5, units = "in")

## =========================
## Figure_3
## =========================
setwd("/home/jinxiuyuan/Proj_scCellFishing/paper/section3/figure")

library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(segmented)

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
## Figure 3a-c ----
## =========================
data$SampleID_Celltype <- paste(data$SampleID, data$Celltype, sep = "_")

benchmark_prop <- data %>%
  group_by(SampleID_Celltype, SampleID, Celltype, Cellname,Method, PrecRare, PrecRare_num) %>%
  dplyr::summarise(
    F1        = median(F1, na.rm = TRUE),
    precision = median(precision, na.rm = TRUE),
    recall    = median(recall, na.rm = TRUE),
    .groups = "drop")

p1 <- ggplot(benchmark_prop, aes(x = PrecRare, y = F1, color = Method, group = Method)) +
  stat_summary(fun = median, geom = "line", linewidth = 1) +
  stat_summary(fun = median, geom = "point", size = 2) +
  scale_color_manual(values = Methodcolor) +
  ylim(c(0,1)) +
  theme_classic() +
  labs(x = "Rare-cell proportion", y = "rs-F1 score") +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1,color = "black", size = 10),
        axis.text.y = element_text(color = "black", size = 10))
p1
ggsave(p1, filename = "Fig3a.line.prop.F1.pdf",width= 6, height= 5, units='in')


p2 <- ggplot(benchmark_prop, aes(x = PrecRare, y = precision, color = Method, group = Method)) +
  stat_summary(fun = median, geom = "line", linewidth = 1) +
  stat_summary(fun = median, geom = "point", size = 2) +
  scale_color_manual(values = Methodcolor) +
  ylim(c(0,1)) +
  theme_classic() +
  labs(x = "Rare-cell proportion", y = "rs-precision") +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1,color = "black", size = 10),
        axis.text.y = element_text(color = "black", size = 10))
p2
ggsave(p2, filename = "Fig3b.line.prop.precision.pdf",width= 6, height= 5, units='in')


p3 <- ggplot(benchmark_prop, aes(x = PrecRare, y = recall, color = Method, group = Method)) +
  stat_summary(fun = median, geom = "line", linewidth = 1) +
  stat_summary(fun = median, geom = "point", size = 2) +
  scale_color_manual(values = Methodcolor) +
  ylim(c(0,1)) +
  theme_classic() +
  labs(x = "Rare-cell proportion", y = "rs-recall") +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1,color = "black", size = 10),
        axis.text.y = element_text(color = "black", size = 10))
p3
ggsave(p3, filename = "Fig3c.line.prop.recall.pdf",width= 6, height= 5, units='in')


## =========================
## Figure S6a-b ----
## =========================
piecewise_result <- lapply(names(Methodcolor), function(method_i) {
  
  df_i <- benchmark_prop %>%
    filter(Method == method_i, !is.na(F1), !is.na(PrecRare_num)) %>%
    mutate(log_prop = log10(PrecRare_num))
  
  # Linear model
  fit_lm <- lm(F1 ~ log_prop, data = df_i)
  
  # Davies test
  davies <- davies.test(fit_lm, seg.Z = ~log_prop)
  
  # Segmented model
  fit_seg <- segmented(fit_lm, seg.Z = ~log_prop, npsi = 1)
  
  # R2 of linear model
  r2_lm <- summary(fit_lm)$r.squared
  
  # Segmented R2
  rss_seg <- sum(residuals(fit_seg)^2)
  tss <- sum((df_i$F1 - mean(df_i$F1))^2)
  r2_seg <- 1 - rss_seg/tss
  
  bp <- 10^fit_seg$psi[1, "Est."]
  sl <- slope(fit_seg)$log_prop[, "Est."]
  
  data.frame(
    Method = method_i,
    R2_linear = r2_lm,
    R2_segmented = r2_seg,
    Delta_R2 = r2_seg - r2_lm,
    BIC_linear = BIC(fit_lm),
    BIC_segmented = BIC(fit_seg),
    Breakpoint = bp,
    Slope1 = sl[1],
    Slope2 = sl[2],
    P = davies$p.value
  )
})

piecewise_result <- bind_rows(piecewise_result) %>%
  mutate(Significant = P < 0.05,
         Breakpoint_percent = Breakpoint * 100,
         Delta_BIC = BIC_segmented - BIC_linear)

method_order <- c(
  "aKNNO",
  "RareQ",
  "CellSIUS",
  "Seurat (Louvain)",
  "SCISSORS",
  "Seurat (Leiden)",
  "CIARA",
  "GiniClust3",
  "SCA",
  "RaceID3",
  "RaceID2",
  "EDGE")
  
pvalue_data <- piecewise_result %>%
  mutate(
    Method = factor(Method, levels = rev(method_order)),
    P_label = case_when(
      P < 0.001 ~ "***",
      P < 0.01  ~ "**",
      P < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  )


slope_plot_data <- piecewise_result %>%
  dplyr::select(Method, Slope1, Slope2, P, Significant, Breakpoint_percent) %>%
  pivot_longer(
    cols = c(Slope1, Slope2),
    names_to = "Segment",
    values_to = "Slope"
  ) %>%
  mutate(
    Segment = factor(
      Segment,
      levels = c("Slope1", "Slope2"),
      labels = c("Before breakpoint", "After breakpoint")
    ),
    Method = factor(Method, levels = rev(method_order)))


x_p <- max(c(piecewise_result$Slope1, piecewise_result$Slope2), na.rm = TRUE)

piecewise_result <- piecewise_result %>% filter(Method != "scCAD")
slope_plot_data  <- slope_plot_data %>% filter(Method != "scCAD")
pvalue_data      <- pvalue_data %>% filter(Method != "scCAD")

p4 <- ggplot() +
  geom_segment(data = piecewise_result %>% mutate(Method = factor(Method, levels = rev(method_order))),
               aes(x = Slope1, xend = Slope2, y = Method, yend = Method),
               color = "grey60", linewidth = 0.6) +
  geom_point(data = slope_plot_data,
             aes(x = Slope, y = Method, shape = Segment, color = Segment),
             size = 3) +
  geom_text(data = pvalue_data,
            aes(x = x_p * 1.08, y = Method, label = P_label),
            hjust = 0, size = 4) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
  scale_shape_manual(values = c("Before breakpoint" = 16, "After breakpoint" = 17)) +
  scale_color_manual(values = c("Before breakpoint" = "#3B6FB6", "After breakpoint" = "#D95F02")) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  labs(x = "Slope of F1 score vs. log10(rare-cell proportion)", y = NULL) +
  theme_bw() +
  theme(panel.grid.major.y = element_line(color = "grey70", linetype = 3, linewidth = 0.3),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text = element_text(color = "black", size = 10),
        axis.title = element_text(color = "black", size = 12),
        legend.position = "top")

breakpoint_all <- piecewise_result %>%
  mutate(Method = factor(Method, levels = rev(method_order)))

p5 <- ggplot(breakpoint_all, aes(y = Method)) +
  geom_point(aes(x = Breakpoint_percent), size = 3) +
  geom_vline(xintercept = c(0.125, 0.25, 0.5, 1, 2, 3, 4, 5),
             linetype = 3, color = "grey60", linewidth = 0.3) +
  scale_x_log10(breaks = c(0.125, 0.25, 0.5, 1, 2, 3, 4, 5),
                labels = c("0.125%", "0.25%", "0.5%", "1%", "2%", "3%", "4%", "5%")) +
  labs(x = "Estimated breakpoint", y = NULL) +
  theme_bw() +
  theme(panel.grid.major.y = element_line(color = "grey70", linetype = 3, linewidth = 0.3),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title = element_text(size = 12))

p4_p5 <- p4 + p5 + plot_layout(widths = c(1.6, 1))
p4_p5
ggsave(p4_p5, filename = "FigS6a.breakpoint.pdf",width= 10, height= 5, units='in')


## =========================
## Figure S6c ----
## =========================
rho_result <- benchmark_prop %>%
  filter(Method %in% method_order) %>%
  group_by(Method) %>%
  group_modify(~{
    cor_precision <- cor.test(.x$PrecRare_num, .x$precision, method = "spearman", exact = FALSE)
    cor_recall <- cor.test(.x$PrecRare_num, .x$recall, method = "spearman", exact = FALSE)
    
    data.frame(
      rho_precision = unname(cor_precision$estimate),
      p_precision = cor_precision$p.value,
      rho_recall = unname(cor_recall$estimate),
      p_recall = cor_recall$p.value
    )
  }) %>%
  ungroup()

median_precision <- median(rho_result$rho_precision, na.rm = TRUE)
median_recall <- median(rho_result$rho_recall, na.rm = TRUE)

rho_long <- rho_result %>%
  dplyr::select(Method, rho_precision, rho_recall) %>%
  pivot_longer(cols = c(rho_precision, rho_recall),
               names_to = "Metric", values_to = "rho") %>%
  mutate(Metric = recode(Metric, "rho_precision" = "Precision", "rho_recall" = "Recall"),
         Metric = factor(Metric, levels = c("Precision", "Recall")))

wilcox_result <- wilcox.test(rho_result$rho_precision,
                             rho_result$rho_recall,
                             paired = TRUE)

p_value <- wilcox_result$p.value

y_breaks <- sort(unique(c(-1, -0.5, 0, 0.5, 1, median_precision, median_recall)))

p6 <- ggplot(rho_long, aes(x = Metric, y = rho)) +
  geom_hline(yintercept = median_precision, linetype = 2, color = "#8B0000", linewidth = 0.6) +
  geom_hline(yintercept = median_recall, linetype = 2, color = "#8B0000", linewidth = 0.6) +
  geom_boxplot(width = 0.5, outlier.shape = NA, fill = "white",
               color = "black", linewidth = 0.6) +
  geom_line(aes(group = Method), color = "grey70", linewidth = 0.5) +
  geom_point(aes(color = Method), size = 3) +
  scale_color_manual(values = Methodcolor) +
  scale_y_continuous(
    breaks = y_breaks,
    labels = function(x) sprintf("%.2f", x),
    limits = c(-1, 1)
  ) +
  labs(x = NULL, y = "Spearman correlation coefficient (ρ)") +
  annotate("text", x = 1.5, y = Inf,
           label = paste0("Paired Wilcoxon test\np = ",
                          format.pval(p_value, digits = 2, eps = 0.001)),
           vjust = 1.5, size = 4) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        legend.position = "none",
        axis.text = element_text(size = 10, color = "black"),
        axis.title = element_text(size = 12, color = "black"))
p6
ggsave(p6, filename = "FigS6c.boxplot.corr.pdf",width= 4, height= 4, units='in')

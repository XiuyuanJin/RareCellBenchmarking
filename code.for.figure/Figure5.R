## =========================
## Figure_5
## =========================
setwd("/home/jinxiuyuan/Proj_scCellFishing/paper/section5/figure")

library(dplyr)
library(ggplot2)
library(broom)
library(purrr)
library(ggrepel)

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
## Figure 5a
## =========================
time_summary <- data %>%
  group_by(Method, SampleID, Celltype, PrecRare) %>%
  summarise(Time = median(Time, na.rm = TRUE), .groups = "drop")

method_order_time <- time_summary %>%
  group_by(Method) %>%
  summarise(median_Time = median(Time, na.rm = TRUE), .groups = "drop") %>%
  arrange(median_Time) %>%
  pull(Method)

time_summary$Method <- factor(time_summary$Method, levels = method_order_time)

adjacent_pairs <- tibble(
  group1 = head(method_order_time, -1),
  group2 = tail(method_order_time, -1)
)

wilcox_results <- map2_dfr(adjacent_pairs$group1, adjacent_pairs$group2, function(m1, m2) {
  paired_data <- inner_join(
    time_summary %>% filter(Method == m1) %>% dplyr::select(SampleID, Celltype, PrecRare, Time1 = Time),
    time_summary %>% filter(Method == m2) %>% dplyr::select(SampleID, Celltype, PrecRare, Time2 = Time),
    by = c("SampleID", "Celltype", "PrecRare")
  )
  
  test_result <- wilcox.test(paired_data$Time1, paired_data$Time2, paired = TRUE, exact = FALSE)
  tibble(group1 = m1, group2 = m2, n = nrow(paired_data), p = test_result$p.value)
}) %>%
  mutate(
    p.signif = case_when(
      p < 0.001 ~ "***",
      p < 0.01  ~ "**",
      p < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

wilcox_results

wilcox_results <- wilcox_results %>%
  mutate(
    x1 = match(group1, method_order_time),
    x2 = match(group2, method_order_time),
    y.position = max(time_summary$Time, na.rm = TRUE) * 5,
    y.tip = y.position / 1.12,
    y.label = y.position * 1.08)


p1 <- ggplot(time_summary, aes(x = Method, y = Time, fill = Method)) +
  geom_violin(trim = FALSE, alpha = 0.5, width = 0.9, color = "black", linewidth = 0.4) +
  geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.8, linewidth = 0.4) +
  geom_segment(data = wilcox_results, aes(x = x1, xend = x2, y = y.position, yend = y.position),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = wilcox_results, aes(x = x1, xend = x1, y = y.position, yend = y.tip),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = wilcox_results, aes(x = x2, xend = x2, y = y.position, yend = y.tip),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(data = wilcox_results, aes(x = (x1 + x2) / 2, y = y.label, label = p.signif),
            inherit.aes = FALSE, size = 4) +
  scale_y_log10(
    breaks = 10^(-1:3),
    labels = scales::trans_format(
      "log10",
      scales::math_format(10^.x)
    ),
    expand = expansion(mult = c(0.02, 0.05))
  ) +
  scale_fill_manual(values = Methodcolor) +
  geom_hline(yintercept = 60, linetype = "dashed", color = "grey30", linewidth = 0.3) +
  geom_hline(yintercept = 10, linetype = "dashed", color = "grey30", linewidth = 0.3) +
  labs(x = NULL, y = "Running time (minutes)") +
  theme_classic() +
  theme(legend.position = "none",
        axis.title.y = element_text(color = "black", size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 12),
        axis.text.y = element_text(color = "black", size = 12))
p1
ggsave(p1, filename = "Fig5a.time.pdf",width= 8, height= 5, units='in')


## =========================
## Figure 5b
## =========================
time_cell_summary <- data %>% 
  group_by(Method, SampleID, Celltype, PrecRare, Total_cell_number ) %>%
  summarise(Time = median(Time, na.rm = TRUE), .groups = "drop" )

time_cell_summary <- time_cell_summary %>%
  mutate(
    Cell_number_bin = cut(
      Total_cell_number,
      breaks = c(0,2000,4000,6000,9000,12000,Inf),
      labels=c("<2k","2-4k","4-6k","6-9k","9-12k","≥12k"),
      right = FALSE
    )
  )

time_cell_summary$Cell_number_bin <- factor(
  time_cell_summary$Cell_number_bin,
  levels = c("<2k","2-4k","4-6k","6-9k","9-12k","≥12k"))

time_bin_summary <- time_cell_summary %>%
  group_by(Method, Cell_number_bin) %>%
  summarise(Median_Time = median(Time, na.rm = TRUE), .groups = "drop")

p2 <- ggplot(time_bin_summary,aes(x = Cell_number_bin,y = Median_Time,color = Method,group = Method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_y_log10(labels = scales::trans_format("log10", scales::math_format(10^.x))) +
  scale_color_manual(values = Methodcolor) +    
  theme_classic() +
  labs(x = "Number of cells", y = "Median runtime (min)") +
  theme(axis.title = element_text(color = "black",size = 14),
        axis.text = element_text(color = "black",size = 12))
p2
ggsave(p2, filename = "Fig5b.time.datasize.pdf",width= 6, height= 4, units='in')


## =========================
## Figure 5c
## =========================
time_scaling_data <- data %>%
  group_by(Method,SampleID,Celltype,PrecRare,Total_cell_number) %>%
  summarise(Time = median(Time, na.rm = TRUE), .groups = "drop")

runtime_scaling_sample <- time_scaling_data %>%
  group_by(Method) %>%
  filter(n_distinct(Total_cell_number) > 2) %>%
  do(tidy(lm(log10(Time)~log10(Total_cell_number),data=.))) %>%
  filter(term=="log10(Total_cell_number)")

beta_order <- runtime_scaling_sample %>%
  arrange(estimate) %>%
  pull(Method)

beta_df <- runtime_scaling_sample %>%
  mutate(Method = factor(Method, levels = rev(beta_order)),
         beta_label = sprintf("%.2f", estimate))

p3 <- ggplot(beta_df, aes(x = estimate, y = Method, color = Method)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = estimate, yend = Method), color = "grey70", linewidth = 0.6) +
  geom_point(size = 5) +
  geom_text(aes(label = beta_label), hjust = -0.5, size = 3.5, color = "black") +
  scale_color_manual(values = Methodcolor) +
  scale_x_continuous(limits = c(0, 2.6), breaks = c(0, 0.5, 1, 1.5, 2, 2.5),
                     expand = expansion(mult = c(0, 0.08))) +
  labs(x = expression("Scaling coefficient (" * beta * ")"), y = NULL) +
  theme_classic() +
  theme(legend.position = "none",
        axis.title = element_text(color = "black", size = 14),
        axis.text = element_text(color = "black", size = 11))

p3
ggsave(p3, filename = "Fig5c.time.datasize.pdf",width= 3, height= 4, units='in')


## =========================
## Figure S10a
## =========================
runtime_IQR <- time_cell_summary %>%
  group_by(Method) %>%
  summarise(
    IQR_Time = IQR(Time, na.rm = TRUE),
    Median_Time = median(Time, na.rm = TRUE),
    .groups = "drop")

runtime_summary <- runtime_scaling_sample %>%
  ungroup() %>%
  dplyr::select(Method, Beta = estimate) %>%
  left_join(runtime_IQR, by = "Method") %>%
  mutate(
    Beta_rank = rank(Beta, ties.method = "average"),
    IQR_rank = rank(IQR_Time, ties.method = "average")
  ) %>%
  arrange(Beta_rank)


IQR_order <- runtime_IQR %>%
  arrange(IQR_Time) %>%
  pull(Method)

IQR_df <- runtime_summary %>%
  mutate(Method = factor(Method, levels = rev(IQR_order)),
         IQR_label = sprintf("%.2f", IQR_Time))

p4 <- ggplot(IQR_df, aes(x = IQR_Time, y = Method, color = Method)) +
  geom_segment(aes(x = 0.1, xend = IQR_Time, yend = Method), color = "grey70", linewidth = 0.6) +
  geom_point(size = 3) +
  geom_text(aes(label = IQR_label), hjust = -0.4, size = 3.5, color = "black") +
  scale_color_manual(values = Methodcolor) +
  scale_x_log10(
    breaks = c(0.5, 1, 2, 5, 10, 50, 100, 300),
    labels = c("0.5", "1", "2", "5", "10", "50", "100", "300"),
    expand = expansion(mult = c(0.03, 0.18))
  ) +
  labs(x = "Runtime IQR (min)", y = NULL) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.title = element_text(color = "black", size = 14),
    axis.text = element_text(color = "black", size = 11)
  )

p4
ggsave(p4, filename = "FigS10a.time.IQR.pdf",width= 4, height= 5, units='in')


## =========================
## Figure S10b
## =========================
cor_beta_IQR <- cor.test(runtime_summary$Beta_rank,runtime_summary$IQR_rank,method = "spearman")

rho <- unname(cor_beta_IQR$estimate)
p_value <- cor_beta_IQR$p.value

p5 <- ggplot(runtime_summary, aes(x = Beta_rank, y = IQR_rank, color = Method)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey60", linewidth = 0.5) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = Method), color = "black", size = 3.5) +
  scale_color_manual(values = Methodcolor) +
  scale_x_continuous(breaks = 1:13) +
  scale_y_continuous(breaks = 1:13) +
  annotate(
    "text",
    x = 1, y = 13,
    hjust = 0, vjust = 1,
    label = paste0("Spearman \u03c1 = ", sprintf("%.2f", rho),
                   "\nP = ", format.pval(p_value, digits = 2, eps = 0.001)),
    size = 4
  ) +
  labs(x = expression(beta*" rank"), y = "Runtime IQR rank") +
  theme_classic() +
  theme(legend.position = "none",
        axis.title = element_text(size = 13, color = "black"),
        axis.text = element_text(size = 11, color = "black"))
p5
ggsave(p5, filename = "FigS10b.time.rank.pdf",width= 5, height= 5, units='in')


## =========================
## Figure 5d
## =========================
memory_file <- "/home/jinxiuyuan/Proj_scCellFishing/output/Memory/memory_13methods_repeat1.csv"

memory_data <- read.csv(memory_file, stringsAsFactors = FALSE) %>%
  filter(Repeat == 1) %>%
  mutate(Method = dplyr::recode(Method,
                                "scCAD_0.01" = "scCAD",
                                "Seurat_Leiden_res0.8"  = "Seurat (Leiden)",
                                "Seurat_Louvain_res0.8" = "Seurat (Louvain)"))

memory_summary <- memory_data %>%
  filter(is.finite(MaxRSS_GiB), MaxRSS_GiB > 0)

method_order_memory <- memory_summary %>%
  group_by(Method) %>%
  summarise(median_memory = median(MaxRSS_GiB), .groups = "drop") %>%
  arrange(median_memory, Method) %>%
  pull(Method)

memory_summary$Method <- factor(memory_summary$Method, levels = method_order_memory)

adjacent_pairs_memory <- tibble(
  group1 = head(method_order_memory, -1),
  group2 = tail(method_order_memory, -1))

wilcox_memory <- purrr::map2_dfr(adjacent_pairs_memory$group1, adjacent_pairs_memory$group2,
                                 function(m1, m2) {
                                   paired_data <- inner_join(
                                     memory_summary %>% filter(Method == m1) %>%
                                       dplyr::select(SampleID, Celltype, PrecRare, Memory1 = MaxRSS_GiB),
                                     memory_summary %>% filter(Method == m2) %>%
                                       dplyr::select(SampleID, Celltype, PrecRare, Memory2 = MaxRSS_GiB),
                                     by = c("SampleID", "Celltype", "PrecRare")
                                   )
                                   
                                   p <- if (nrow(paired_data) < 2) {
                                     NA_real_
                                   } else if (all(paired_data$Memory1 == paired_data$Memory2)) {
                                     1
                                   } else {
                                     wilcox.test(paired_data$Memory1, paired_data$Memory2,
                                                 paired = TRUE, exact = FALSE)$p.value
                                   }
                                   
                                   tibble(group1 = m1, group2 = m2, n = nrow(paired_data), p = p)
                                 }) %>%
  mutate(
    p.signif = case_when(
      is.na(p)  ~ "",
      p < 0.001 ~ "***",
      p < 0.01  ~ "**",
      p < 0.05  ~ "*",
      TRUE      ~ "ns"
    ),
    x1 = match(group1, method_order_memory),
    x2 = match(group2, method_order_memory),
    y.position = max(memory_summary$MaxRSS_GiB) * 1.35,
    y.tip = y.position / 1.08,
    y.label = y.position * 1.08
  )

wilcox_memory

p6 <- ggplot(memory_summary, aes(x = Method, y = MaxRSS_GiB, fill = Method)) +
  geom_violin(trim = FALSE, alpha = 0.5, width = 0.9, color = "black", linewidth = 0.4) +
  geom_boxplot(width = 0.18, outlier.shape = NA, alpha = 0.8, linewidth = 0.4) +
  geom_segment(data = wilcox_memory, aes(x = x1, xend = x2, y = y.position, yend = y.position),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = wilcox_memory, aes(x = x1, xend = x1, y = y.position, yend = y.tip),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_segment(data = wilcox_memory, aes(x = x2, xend = x2, y = y.position, yend = y.tip),
               inherit.aes = FALSE, linewidth = 0.3) +
  geom_text(data = wilcox_memory, aes(x = (x1 + x2) / 2, y = y.label, label = p.signif),
            inherit.aes = FALSE, size = 4) +
  scale_y_log10(labels = scales::label_number(),
                expand = expansion(mult = c(0.02, 0.05))) +
  scale_fill_manual(values = Methodcolor) +
  labs(x = NULL, y = "Peak memory usage (GiB)") +
  theme_classic() +
  theme(legend.position = "none",
        axis.title.y = element_text(color = "black", size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1, color = "black", size = 12),
        axis.text.y = element_text(color = "black", size = 12))

p6
ggsave("Fig5d.memory.pdf", plot = p6, width = 8, height = 5, units = "in")


## =========================
## Figure 5e
## =========================
memory_cell_summary <- memory_summary %>%
  filter(is.finite(Total_cell_number), Total_cell_number > 0) %>%
  mutate(Cell_number_bin = cut(
    Total_cell_number,
    breaks = c(0, 2000, 4000, 6000, 9000, 12000, Inf),
    labels = c("<2k", "2-4k", "4-6k", "6-9k", "9-12k", "≥12k"),
    right = FALSE
  ))

memory_bin_summary <- memory_cell_summary %>%
  group_by(Method, Cell_number_bin) %>%
  summarise(Median_Memory = median(MaxRSS_GiB), .groups = "drop")

p7 <- ggplot(memory_bin_summary,
             aes(x = Cell_number_bin, y = Median_Memory, color = Method, group = Method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_y_log10(labels = scales::label_number()) +
  scale_color_manual(values = Methodcolor) +
  theme_classic() +
  labs(x = "Number of cells", y = "Median peak memory usage (GiB)") +
  theme(axis.title = element_text(color = "black", size = 14),
        axis.text = element_text(color = "black", size = 12))

p7
ggsave("Fig5e.memory.datasize.pdf", plot = p7, width = 6, height = 4, units = "in")


## =========================
## Figure 5f
## =========================
memory_scaling <- memory_cell_summary %>%
  group_by(Method) %>%
  filter(n_distinct(Total_cell_number) > 2) %>%
  do(broom::tidy(lm(log10(MaxRSS_GiB) ~ log10(Total_cell_number), data = .))) %>%
  ungroup() %>%
  filter(term == "log10(Total_cell_number)")

beta_order_memory <- memory_scaling %>%
  arrange(estimate, Method) %>%
  pull(Method) %>%
  as.character()

beta_memory_df <- memory_scaling %>%
  mutate(Method = factor(as.character(Method), levels = rev(beta_order_memory)),
         beta_label = sprintf("%.2f", estimate))

p8 <- ggplot(beta_memory_df, aes(x = estimate, y = Method, color = Method)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_segment(aes(x = 0, xend = estimate, yend = Method),
               color = "grey70", linewidth = 0.6) +
  geom_point(size = 5) +
  geom_text(aes(label = beta_label), hjust = -0.5, size = 3.5, color = "black") +
  scale_color_manual(values = Methodcolor) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = expression("Memory scaling coefficient (" * beta * ")"), y = NULL) +
  theme_classic() +
  theme(legend.position = "none",
        axis.title = element_text(color = "black", size = 14),
        axis.text = element_text(color = "black", size = 11))

p8
ggsave("Fig5f.memory.scaling.pdf", plot = p8, width = 3, height = 4, units = "in")


## =========================
## Figure S10c
## =========================
memory_IQR <- memory_cell_summary %>%
  group_by(Method) %>%
  summarise(
    IQR_Memory = IQR(MaxRSS_GiB, na.rm = TRUE),
    Median_Memory = median(MaxRSS_GiB, na.rm = TRUE),
    .groups = "drop"
  )

memory_IQR_summary <- memory_scaling %>%
  ungroup() %>%
  dplyr::select(Method, Beta = estimate) %>%
  left_join(memory_IQR, by = "Method") %>%
  mutate(
    Beta_rank = rank(Beta, ties.method = "average"),
    IQR_rank = rank(IQR_Memory, ties.method = "average")
  ) %>%
  arrange(Beta_rank)


IQR_order <- memory_IQR %>%
  arrange(IQR_Memory) %>%
  pull(Method)

IQR_df <- memory_IQR_summary %>%
  mutate(Method = factor(Method, levels = rev(IQR_order)),
         IQR_label = sprintf("%.2f", IQR_Memory))

p9 <- ggplot(IQR_df, aes(x = IQR_Memory, y = Method, color = Method)) +
  geom_segment(aes(x = 0.1, xend = IQR_Memory, yend = Method),
               color = "grey70", linewidth = 0.6) +
  geom_point(size = 3) +
  geom_text(aes(label = IQR_label), hjust = -0.4, size = 3.5, color = "black") +
  scale_color_manual(values = Methodcolor) +
  scale_x_log10(
    labels = scales::label_number(),
    expand = expansion(mult = c(0.03, 0.18))
  ) +
  labs(x = "Peak memory IQR (GiB)", y = NULL) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.title = element_text(color = "black", size = 14),
    axis.text = element_text(color = "black", size = 11)
  )

p9
ggsave("FigS10c.memory.IQR.pdf", plot = p9, width = 4, height = 5, units = "in")


## =========================
## Figure S10d
## =========================
cor_beta_IQR <- cor.test(memory_IQR_summary$Beta_rank, memory_IQR_summary$IQR_rank,
                         method = "spearman")

rho <- unname(cor_beta_IQR$estimate)
p_value <- cor_beta_IQR$p.value
n_methods <- nrow(memory_IQR_summary)

p10 <- ggplot(memory_IQR_summary, aes(x = Beta_rank, y = IQR_rank, color = Method)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2,
              color = "grey60", linewidth = 0.5) +
  geom_point(size = 3) +
  ggrepel::geom_text_repel(aes(label = Method), color = "black", size = 3.5) +
  scale_color_manual(values = Methodcolor) +
  scale_x_continuous(breaks = seq_len(n_methods)) +
  scale_y_continuous(breaks = seq_len(n_methods)) +
  annotate(
    "text", x = 1, y = n_methods,
    hjust = 0, vjust = 1,
    label = paste0("Spearman \u03c1 = ", sprintf("%.2f", rho), "\n",
                   if (p_value < 0.001) "P < 0.001" else
                     paste0("P = ", format.pval(p_value, digits = 2))),
    size = 4
  ) +
  labs(x = expression(beta * " rank"), y = "Peak memory IQR rank") +
  theme_classic() +
  theme(legend.position = "none",
        axis.title = element_text(size = 13, color = "black"),
        axis.text = element_text(size = 11, color = "black"))

p10
ggsave("FigS10d.memory.rank.pdf", plot = p10, width = 5, height = 5, units = "in")
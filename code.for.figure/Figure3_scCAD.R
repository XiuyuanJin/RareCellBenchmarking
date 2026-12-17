## =========================
## Figure_3
## =========================
setwd("/home/jinxiuyuan/Proj_scCellFishing/paper/section3/figure")

library(dplyr)
library(ggplot2)

load("/home/jinxiuyuan/Proj_scCellFishing/output/benchmarking.result.scCAD.RData")

Methodcolor <- c(
  "scCAD(1%)" = "#08306B",
  "scCAD(2%)" = "#2171B5",
  "scCAD(3%)" = "#4292C6",
  "scCAD(4%)" = "#6BAED6",
  "scCAD(5%)" = "#C6DBEF")


## =========================
## Figure 3d-f ----
## =========================
benchmark_prop <- data %>%
  group_by(SampleID, Celltype, Cellname,Method, PrecRare, PrecRare_num) %>%
  dplyr::summarise(
    F1        = median(F1, na.rm = TRUE),
    precision = median(precision, na.rm = TRUE),
    recall    = median(recall, na.rm = TRUE),
    .groups = "drop")


method_order <- c("scCAD(1%)","scCAD(2%)","scCAD(3%)","scCAD(4%)","scCAD(5%)")
benchmark_prop$Method <- factor(benchmark_prop$Method,levels = method_order)

p1 <- ggplot(benchmark_prop, aes(x = PrecRare, y = precision, color = Method, group = Method)) +
  stat_summary(fun = median, geom = "line", linewidth = 1) +
  stat_summary(fun = median, geom = "point", size = 2) +
  scale_color_manual(values = Methodcolor) +
  ylim(c(0,1)) +
  theme_classic() +
  labs(x = "Rare-cell proportion", y = "rs-precision") +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1,color = "black", size = 10),
        axis.text.y = element_text(color = "black", size = 10))
p1
ggsave(p1, filename = "Fig3d.line.scCAD.precision.pdf",width= 6, height= 5, units='in')


p2 <- ggplot(benchmark_prop, aes(x = PrecRare, y = recall, color = Method, group = Method)) +
  stat_summary(fun = median, geom = "line", linewidth = 1) +
  stat_summary(fun = median, geom = "point", size = 2) +
  scale_color_manual(values = Methodcolor) +
  ylim(c(0,1)) +
  theme_classic() +
  labs(x = "Rare-cell proportion", y = "rs-recall") +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1,color = "black", size = 10),
        axis.text.y = element_text(color = "black", size = 10))
p2
ggsave(p2, filename = "Fig3e.line.scCAD.recall.pdf",width= 6, height= 5, units='in')


p3 <- ggplot(benchmark_prop, aes(x = PrecRare, y = F1, color = Method, group = Method)) +
  stat_summary(fun = median, geom = "line", linewidth = 1) +
  stat_summary(fun = median, geom = "point", size = 2) +
  scale_color_manual(values = Methodcolor) +
  ylim(c(0,1)) +
  theme_classic() +
  labs(x = "Rare-cell proportion", y = "rs-F1 score") +
  theme(legend.position = "right",
        axis.text.x = element_text(angle = 45, hjust = 1,color = "black", size = 10),
        axis.text.y = element_text(color = "black", size = 10))
p3
ggsave(p3, filename = "Fig3f.line.scCAD.F1.pdf",width= 6, height= 5, units='in')

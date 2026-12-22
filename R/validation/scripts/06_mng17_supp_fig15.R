library(ggplot2); library(patchwork)
D <- "output/maas/"   # run 03 and 05 first
L <- readRDS(paste0(D, "maas_spot_level.rds"))
p <- "MNG_Sample_17"; d <- L$meta[L$meta$pt == p, ]
d$angio <- L$angio.sum[rownames(d)]; d$immune <- L$immune.sum[rownames(d)]; d$X <- -d$x; d$Y <- -d$y
pl <- read.csv(paste0(D, "mng17/mng17_gnn_region_outlines.csv"))
pl$cls <- c(MI = "Merlin-intact", IE = "Immune-enriched", HM = "Hypermitotic")[pl$cls]
ecol <- c(`Merlin-intact` = "black", `Immune-enriched` = "#2F6EBA", Hypermitotic = "#6B3A96")
qa <- quantile(L$angio.sum, c(0.01, 0.99)); qi <- quantile(L$immune.sum, c(0.01, 0.99))
d$angio_c <- pmin(pmax(d$angio, qa[1]), qa[2]); d$immune_c <- pmin(pmax(d$immune, qi[1]), qi[2])
mp <- function(v, ttl, lim) ggplot(d, aes(X, Y)) + geom_point(aes(color = .data[[v]]), size = 0.75, shape = 16) +
  scale_color_gradient(low = "grey80", high = "#E8382A", name = ttl, limits = lim) +
  geom_path(data = pl, aes(X, Y, group = comp), colour = ecol[pl$cls], linewidth = 1.6, inherit.aes = FALSE) +
  coord_fixed(ratio = sqrt(3), clip = "off") + theme_void(base_size = 12) + ggtitle(ttl) +
  theme(plot.title = element_text(hjust = 0.5, size = 16), panel.border = element_rect(color = "#E3A33A", fill = NA, linewidth = 1.2),
        legend.position = "bottom", legend.title.position = "top", legend.title = element_text(hjust = 0.5, size = 10),
        legend.key.width = unit(1.6, "cm"), legend.key.height = unit(0.3, "cm"), plot.margin = margin(6, 10, 6, 10))
leg <- ggplot(data.frame(cls = factor(names(ecol), levels = names(ecol)), y = 3:1)) +
  geom_tile(aes(x = 1, y = y, fill = cls), width = 0.9, height = 0.6) + geom_text(aes(x = 1.7, y = y, label = cls), hjust = 0, size = 5) +
  scale_fill_manual(values = ecol) + coord_cartesian(xlim = c(0.4, 4.2), ylim = c(0.5, 3.5), clip = "off") + theme_void() + theme(legend.position = "none")
fig <- (mp("angio_c", "Angiogenesis module expression", qa) | mp("immune_c", "Immune module expression", qi)) /
  (plot_spacer() | leg | plot_spacer()) + plot_layout(heights = c(5, 1.4))
for (ext in c("png", "pdf")) ggsave(paste0(D, "figures/Supplementary_Figure_15_MNG17_subclones.", ext), fig, width = 11, height = 6.6, dpi = 200, bg = "white")

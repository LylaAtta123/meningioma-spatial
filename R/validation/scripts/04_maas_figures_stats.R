## Figures and statistics for the Maas et al. cohort (manuscript method), plus the cross-cohort reviewer figure
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(dplyr) })
out <- "output/maas"   # run 01, 02 and 03 first; fig <- file.path(out, "figures"); dir.create(fig, showWarnings = FALSE)
S <- read.csv(file.path(out, "maas_sample_summary_manuscript_method.csv"))
L <- readRDS(file.path(out, "maas_spot_level.rds"))
hl <- c("ben-2", "ben-3", "ben-1", "int-A", "int-B")
hcol <- c(`ben-2` = "#6BAED6", `ben-3` = "#2B5C8A", `ben-1` = "#3E9B73", `int-A` = "#E3A33A", `int-B` = "#C8622E")
cl <- c("Merlin-intact", "Immune-enriched", "Hypermitotic")
ccol <- c(`Merlin-intact` = "#6BAED6", `Immune-enriched` = "#3E9B73", Hypermitotic = "#E3A33A")
S$heidelberg <- factor(S$heidelberg, levels = hl)
S$choudhury_approx <- factor(S$choudhury_approx, levels = cl)
th <- theme_classic(base_size = 11) + theme(axis.text = element_text(color = "black"), legend.position = "none",
                                           axis.text.x = element_text(angle = 40, hjust = 1))

## ---------- statistics ----------
pw <- function(d, v, g, lv) {
  d <- d[!is.na(d[[v]]) & !is.na(d[[g]]), ]; lv <- lv[lv %in% d[[g]]]
  bind_rows(lapply(combn(lv, 2, simplify = FALSE), function(p) {
    x <- d[[v]][d[[g]] == p[1]]; y <- d[[v]][d[[g]] == p[2]]
    w <- suppressWarnings(wilcox.test(y, x, conf.int = TRUE, exact = TRUE))
    data.frame(measure = v, group1 = p[1], group2 = p[2], n1 = length(x), n2 = length(y), W = unname(w$statistic), p = w$p.value,
               HL = unname(w$estimate), CI_low = w$conf.int[1], CI_high = w$conf.int[2],
               r = 2 * unname(w$statistic) / (length(x) * length(y)) - 1)
  })) %>% mutate(p_BH = p.adjust(p, "BH"))
}
mv <- c("angio_avg", "immune_avg", "hotspot_scale_mm")
statH <- bind_rows(lapply(mv, function(v) pw(S, v, "heidelberg", hl)))
statC <- bind_rows(lapply(mv, function(v) pw(S, v, "choudhury_approx", cl)))
write.csv(statH, file.path(out, "maas_pairwise_heidelberg.csv"), row.names = FALSE)
write.csv(statC, file.path(out, "maas_pairwise_choudhury.csv"), row.names = FALSE)

## ---------- boxplots with pairwise brackets ----------
bx <- function(v, g, lv, cols, yl, st) {
  d <- S[!is.na(S[[v]]) & !is.na(S[[g]]), ]
  s <- st[st$measure == v, ]; rng <- range(d[[v]]); step <- diff(rng) * 0.075
  s$x1 <- match(s$group1, lv); s$x2 <- match(s$group2, lv)
  s <- s[order(s$x2 - s$x1, s$x1), ]; s$y <- rng[2] + step * seq_len(nrow(s))
  ggplot(d, aes(.data[[g]], .data[[v]], fill = .data[[g]])) +
    geom_boxplot(outlier.shape = NA, width = 0.7) + geom_jitter(width = 0.08, pch = 21, fill = "grey75", size = 2) +
    geom_segment(data = s, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.3) +
    geom_segment(data = s, aes(x = x1, xend = x1, y = y, yend = y - step * 0.25), inherit.aes = FALSE, linewidth = 0.3) +
    geom_segment(data = s, aes(x = x2, xend = x2, y = y, yend = y - step * 0.25), inherit.aes = FALSE, linewidth = 0.3) +
    geom_text(data = s, aes(x = (x1 + x2) / 2, y = y + step * 0.35, label = sprintf("p=%.3f", p)), inherit.aes = FALSE, size = 2.6) +
    scale_fill_manual(values = cols) + scale_x_discrete(drop = FALSE) +
    labs(x = "Methylation Class", y = yl) + th
}
yA <- "Average angiogenesis module expression"; yI <- "Average immune module expression"; yH <- "Average angiogenic hotspot scale (mm)"
save2 <- function(p, f, w, h) { ggsave(file.path(fig, paste0(f, ".pdf")), p, width = w, height = h)
  ggsave(file.path(fig, paste0(f, ".png")), p, width = w, height = h, dpi = 300) }
save2(bx("immune_avg", "heidelberg", hl, hcol, yI, statH), "Immune_boxplot_heidelberg", 4.5, 5)
save2(bx("angio_avg", "heidelberg", hl, hcol, yA, statH) + ggtitle("A") + bx("hotspot_scale_mm", "heidelberg", hl, hcol, yH, statH) + ggtitle("B"),
      "Angio_hotspot_boxplots_heidelberg", 9, 5)
save2(bx("angio_avg", "choudhury_approx", cl, ccol, yA, statC) + ggtitle("A") + bx("immune_avg", "choudhury_approx", cl, ccol, yI, statC) + ggtitle("B") +
      bx("hotspot_scale_mm", "choudhury_approx", cl, ccol, yH, statC) + ggtitle("C"), "Modules_boxplots_choudhury_approx", 11, 4.5)

## ---------- spatial maps ----------
meta <- L$meta; ord <- S$pt[order(S$heidelberg, S$pt)]
panel <- function(p, val, lims, title_fill) {
  d <- meta[meta$pt == p, ]; d$v <- pmin(pmax(val[rownames(d)], lims[1]), lims[2])
  ggplot(d, aes(x, -y, color = v)) + geom_point(size = 0.25, shape = 16) + coord_fixed(ratio = sqrt(3)) +
    scale_color_gradient(low = "grey85", high = "#8B1A1A", limits = lims, name = title_fill) +
    theme_void() + theme(plot.background = element_rect(fill = "white", color = NA), panel.border = element_rect(color = hcol[as.character(S$heidelberg[S$pt == p])], fill = NA, linewidth = 1.2),
                         legend.position = "none", plot.margin = margin(3, 3, 3, 3))
}
legend_panel <- function(extra = NULL) {
  ld <- data.frame(h = factor(hl, levels = hl), x = 1, y = rev(seq_along(hl)))
  ggplot(ld, aes(x, y)) + geom_point(aes(fill = h), shape = 21, size = 3.5) + geom_text(aes(label = h), hjust = 0, nudge_x = 0.35, size = 3.2) +
    annotate("text", x = 0.8, y = length(hl) + 1, label = "Methylation Class", hjust = 0, fontface = "bold", size = 4) +
    scale_fill_manual(values = hcol) + coord_cartesian(xlim = c(0.7, 4), ylim = c(0.3, length(hl) + 1.6), clip = "off") + theme_void() + theme(legend.position = "none", plot.background = element_rect(fill = "white", color = NA))
}
grid_map <- function(val, lab, f) {
  lims <- as.numeric(quantile(val, c(0.01, 0.99)))
  ps <- lapply(ord, panel, val = val, lims = lims, title_fill = lab)
  bar <- ggplot(data.frame(x = 1, y = 1, v = lims), aes(x, y, color = v)) + geom_point(alpha = 0) +
    scale_color_gradient(low = "grey85", high = "#8B1A1A", limits = lims, name = lab) + theme_void() +
    theme(legend.position = "bottom", legend.key.width = unit(1.2, "cm")) + guides(color = guide_colorbar(title.position = "top", alpha = 1))
  p <- wrap_plots(c(ps, list(legend_panel(), bar)), ncol = 4)
  save2(p & theme(plot.background = element_rect(fill = "white", color = NA)), f, 9, 11)
}
grid_map(L$immune.sum, "Immune module expression", "Immune_spatial_maps")
grid_map(L$angio.sum, "Angiogenesis module expression", "Angio_spatial_maps")

## hotspot maps
pal <- c("#E15759", "#F28E2B", "#EDC948", "#B6D957", "#59A14F", "#4EB5A6", "#76B7B2", "#4E79A7", "#8CA0E8", "#B07AA1", "#D37295", "#9C755F")
hpanel <- function(p) {
  d <- meta[meta$pt == p, ]; cm <- L$hot[[p]]$coms; d$h <- NA; d[names(cm), "h"] <- as.character(as.integer(factor(cm)) %% length(pal) + 1)
  ggplot(d, aes(x, -y)) + geom_point(data = d[is.na(d$h), ], color = "grey85", size = 0.25, shape = 16) +
    geom_point(data = d[!is.na(d$h), ], aes(color = h), size = 0.35, shape = 16) + scale_color_manual(values = setNames(pal, seq_along(pal))) +
    coord_fixed(ratio = sqrt(3)) + theme_void() + theme(plot.background = element_rect(fill = "white", color = NA)) +
    theme(panel.border = element_rect(color = hcol[as.character(S$heidelberg[S$pt == p])], fill = NA, linewidth = 1.2),
          legend.position = "none", plot.margin = margin(3, 3, 3, 3))
}
hpal_old <- c("#E8462E","#EF7D3B","#F3A43F","#F7C95A","#F2EC5C","#C9E85A","#9BDC5E","#7AD38F","#86E0C0","#A6E8E4","#7CC6F0","#4E8EF0","#2020E8","#6B3FD6","#9B40D0","#C84AA8")
pal <- hpal_old
hot_strip <- ggplot(data.frame(x = seq_along(hpal_old), y = 1), aes(x, y)) +
  geom_point(aes(fill = factor(x)), shape = 21, size = 3.2, color = "grey30", stroke = 0.3) + scale_fill_manual(values = hpal_old) +
  annotate("text", x = mean(seq_along(hpal_old)), y = 1.9, label = "10X Visium spots in\nangiogenesis hotspots", fontface = "bold", size = 3.4, lineheight = 0.9) +
  xlim(0, length(hpal_old) + 1) + ylim(0.6, 2.4) + theme_void() + theme(legend.position = "none", plot.background = element_rect(fill = "white", color = NA))
hgrid <- wrap_plots(c(lapply(ord, hpanel), list(legend_panel())), ncol = 4)
save2((hgrid / ((plot_spacer() | hot_strip | plot_spacer()) + plot_layout(widths = c(1, 2, 1))) + plot_layout(heights = c(14, 1))) & theme(plot.background = element_rect(fill = "white", color = NA)), "Hotspot_spatial_maps", 9, 11.8)

## ---------- cross-cohort reviewer figure (both cohorts on the manuscript method) ----------
P <- read.csv("output/primary/primary_sample_summary.csv") %>%
  filter(included_fig3C) %>% transmute(cohort = "This study", meth = gsub("\\.", "-", meth), scale = hotspot_scale_mean)
M <- S %>% filter(!is.na(hotspot_scale_mm)) %>% transmute(cohort = "Maas et al.", meth = as.character(choudhury_approx), heid = as.character(heidelberg), scale = hotspot_scale_mm)
X <- bind_rows(P, M) %>% mutate(cohort = factor(cohort, levels = c("This study", "Maas et al.")),
                                cls2 = factor(ifelse(is.na(meth), "ben-3 (no equivalent)", meth), levels = c("Hypermitotic", "Immune-enriched", "Merlin-intact", "ben-3 (no equivalent)")))
cc <- function(d, lab) { x <- d$scale[d$cohort == "This study"]; y <- d$scale[d$cohort == "Maas et al."]
  w <- suppressWarnings(wilcox.test(y, x, conf.int = TRUE, exact = TRUE))
  data.frame(comparison = lab, n_this_study = length(x), n_maas = length(y), median_this_study = median(x), median_maas = median(y),
             p = w$p.value, HL_maas_minus_this = unname(w$estimate), CI_low = w$conf.int[1], CI_high = w$conf.int[2]) }
CC <- bind_rows(cc(X, "All samples"), cc(X %>% filter(meth == "Merlin-intact"), "Merlin-intact vs ben-2"),
                cc(X %>% filter(meth == "Immune-enriched"), "Immune-enriched vs ben-1"), cc(X %>% filter(meth == "Hypermitotic"), "Hypermitotic vs int-A/int-B"))
write.csv(CC, file.path(out, "cross_cohort_stats_manuscript_method.csv"), row.names = FALSE)
fcol <- c(Hypermitotic = "#1A1A1A", `Immune-enriched` = "#E69F00", `Merlin-intact` = "#56B4E9")
ymax <- max(X$scale) * 1.12; set.seed(1)
p1 <- ggplot(X, aes(cohort, scale)) + geom_boxplot(aes(fill = cohort), outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(color = cls2, shape = cohort), width = 0.1, size = 2.2) +
  scale_fill_manual(values = c(`This study` = "grey88", `Maas et al.` = "grey65"), guide = "none") +
  scale_color_manual(values = c(fcol, `ben-3 (no equivalent)` = "grey45"), name = "Methylation class") +
  scale_shape_manual(values = c(`This study` = 16, `Maas et al.` = 17), guide = "none") +
  annotate("segment", x = 1, xend = 2, y = ymax * 0.97, yend = ymax * 0.97) + annotate("text", x = 1.5, y = ymax, label = sprintf("p = %.2f", CC$p[1]), size = 3.5) +
  labs(x = NULL, y = yH, title = "A  All samples") + theme_classic(base_size = 11) + theme(plot.title = element_text(face = "bold"), axis.text = element_text(color = "black"))
Xc <- X %>% filter(!is.na(meth)) %>% mutate(meth = factor(meth, levels = c("Hypermitotic", "Immune-enriched", "Merlin-intact")))
lab <- data.frame(meth = factor(c("Merlin-intact", "Immune-enriched", "Hypermitotic"), levels = levels(Xc$meth)), p = CC$p[2:4])
p2 <- ggplot(Xc, aes(meth, scale, fill = meth, alpha = cohort, group = interaction(meth, cohort))) +
  geom_boxplot(outlier.shape = NA, width = 0.7, position = position_dodge(0.8), color = "grey20") +
  geom_point(aes(shape = cohort), position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8), size = 2, color = "grey15", fill = "white", alpha = 1) +
  scale_fill_manual(values = fcol, guide = "none") + scale_alpha_manual(values = c(`This study` = 0.95, `Maas et al.` = 0.4), name = "Cohort") +
  scale_shape_manual(values = c(`This study` = 21, `Maas et al.` = 24), name = "Cohort") +
  geom_text(data = lab, aes(meth, ymax, label = sprintf("p = %.2f", p)), inherit.aes = FALSE, size = 3.5) +
  scale_x_discrete(labels = c(Hypermitotic = "Hypermitotic\nvs int-A/B", `Immune-enriched` = "Immune-enriched\nvs ben-1", `Merlin-intact` = "Merlin-intact\nvs ben-2")) +
  labs(x = NULL, y = yH, title = "B  Matched methylation classes") + theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), axis.text = element_text(color = "black")) + guides(alpha = guide_legend(override.aes = list(fill = "grey40")))
save2(p1 + p2 + plot_layout(widths = c(1, 2.2)), "Reviewer_Figure_6_cross_cohort_hotspot_scale", 10.5, 4)
print(CC, digits = 3)

## =========================================================
## Primary cohort statistics (Supplementary Table 3C-D): pairwise Wilcoxon, BH,
## Hodges-Lehmann 95% CI, rank-biserial r, and leave-one-out over hypermitotic tumors.
## =========================================================
suppressPackageStartupMessages({ library(dplyr); library(openxlsx) })
out <- "output/primary"   # run 01_primary_manuscript_method.R first
lv <- c("Merlin-intact", "Immune-enriched", "Hypermitotic")

pairwise_wilcox <- function(df, value, group = "meth") {
  l <- levels(droplevels(factor(df[[group]], levels = lv)))
  bind_rows(lapply(combn(l, 2, simplify = FALSE), function(p) {
    x <- na.omit(df[[value]][df[[group]] == p[1]]); y <- na.omit(df[[value]][df[[group]] == p[2]])
    wt <- suppressWarnings(wilcox.test(y, x, conf.int = TRUE, exact = TRUE))
    data.frame(measure = value, group1 = p[1], group2 = p[2], n1 = length(x), n2 = length(y),
               median1 = median(x), median2 = median(y), W = unname(wt$statistic), p = wt$p.value,
               HL_diff_group2_minus_group1 = unname(wt$estimate), CI95_low = wt$conf.int[1], CI95_high = wt$conf.int[2],
               rank_biserial_r = 2 * unname(wt$statistic) / (length(x) * length(y)) - 1)
  })) %>% mutate(p_BH = p.adjust(p, "BH"))
}

## ---------------- per-sample values and tests ----------------
A <- read.csv(file.path(out, "primary_sample_summary.csv")) %>%
  mutate(meth = factor(gsub("\\.", "-", meth), levels = lv),
         hotspot_scale_mm = hotspot_scale_mean,
         hotspot_scale_mm = ifelse(included_fig3C, hotspot_scale_mm, NA))
statsA <- bind_rows(pairwise_wilcox(A, "angio_avg"), pairwise_wilcox(A, "immune_avg"),
                    pairwise_wilcox(A, "hotspot_scale_mm"))

hm <- A$pt[A$meth == "Hypermitotic"]
loo <- bind_rows(lapply(c("angio_avg", "immune_avg", "hotspot_scale_mm"), function(v) {
  bind_rows(lapply(hm[!is.na(A[[v]][match(hm, A$pt)])], function(drop) {
    pairwise_wilcox(A %>% filter(pt != drop), v) %>% filter(group2 == "Hypermitotic" | group1 == "Hypermitotic") %>%
      mutate(dropped_sample = drop)
  }))
}))
loo_range <- loo %>% group_by(measure, group1, group2) %>%
  summarise(n_dropped = n(), HL_min = min(HL_diff_group2_minus_group1), HL_max = max(HL_diff_group2_minus_group1),
            CI_low_min = min(CI95_low), CI_high_max = max(CI95_high), p_min = min(p), p_max = max(p), .groups = "drop")

## ---------------- workbook ----------------
wb <- createWorkbook()
add <- function(name, df, note) {
  addWorksheet(wb, name); writeData(wb, name, note, startRow = 1)
  writeData(wb, name, df, startRow = 3, headerStyle = createStyle(textDecoration = "bold"))
  setColWidths(wb, name, seq_len(ncol(df)), "auto")
}
add("Primary per sample", A %>% select(pt, meth, n_spots, angio_avg, immune_avg, n_hotspot_components, n_hotspots_kept,
                                       included_fig3C, hotspot_scale_mm),
    "Manuscript method (repo notebooks). hotspot_scale_mm uses Visium spot geometry (49.1 x 85.9 um per array unit). Samples with <=15 hotspot components excluded (3, 11, 17, 25).")
add("Primary pairwise stats", statsA, "Exact two-sided Wilcoxon rank-sum; HL = Hodges-Lehmann difference (group2 - group1) with 95% CI; BH within each measure. Hotspot scale in mm.")
add("Primary leave-one-out", loo, "Hypermitotic comparisons recomputed after dropping each hypermitotic tumor in turn.")
add("Primary LOO range", loo_range, "Range of HL differences, CI bounds and p-values across leave-one-out iterations.")
saveWorkbook(wb, file.path(out, "Primary_cohort_stats.xlsx"), overwrite = TRUE)
write.csv(statsA, file.path(out, "primary_pairwise_stats.csv"), row.names = FALSE)
write.csv(loo, file.path(out, "primary_leave_one_out.csv"), row.names = FALSE)

options(width = 200)
print(statsA %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), row.names = FALSE)
print(loo_range %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), row.names = FALSE)

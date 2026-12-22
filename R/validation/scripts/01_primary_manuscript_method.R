## Faithful re-implementation of LylaAtta123/meningioma-spatial R/svg_modules_clean.ipynb (module averages)
## and R/angio_scale_robustness.ipynb (angiogenesis hotspot scale, 0.25 threshold), applied to visium_all.rds
suppressPackageStartupMessages({library(Matrix);library(RANN);library(igraph);library(sp)})
## Run from R/validation. Inputs: data/visium_all.rds (primary cohort Visium object, built with R/visium_read_data.r),
##         ../objects/module_genes.csv, ../objects/meningioma_methylation_clusters.csv
dat <- "data"; out <- "output/primary"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
v <- readRDS(file.path(dat, "visium_all.rds"))
meta <- v$meta; gene.info <- v$gene.info; rownames(gene.info) <- gene.info$V1
pts <- setdiff(unique(meta$pt), "10B")                                   # exclude 10B (dura)
keep.cells <- rownames(meta)[meta$pt %in% pts]; meta <- meta[keep.cells, ]
mt <- rownames(gene.info)[grepl("MT-", gene.info$V2)]
mt.in <- intersect(rownames(v$counts), mt)
genes <- setdiff(rownames(v$counts), mt)
ci <- match(keep.cells, colnames(v$counts))
ls <- colSums(v$counts)[ci] - colSums(v$counts[mt.in, ci, drop = FALSE])  # libsize after MT removal
names(ls) <- keep.cells
mg <- read.csv("../objects/module_genes.csv", row.names = "X")
mods <- list(`1` = na.omit(mg[, 1]), `4` = na.omit(mg[, 7]))             # 1 = angiogenesis, 4 = immune
mods <- lapply(mods, function(g) g[g != "" & g %in% genes])
sub <- v$counts[unique(unlist(mods)), ci]; rm(v); gc()
lognorm <- log10(t(t(sub) / ls) * median(ls) + 1)

## methylation classes
mc <- read.csv("../objects/meningioma_methylation_clusters.csv", row.names = 1)
mp <- substring(rownames(mc), 1, nchar(rownames(mc)) - 1)
meth <- setNames(mc$cluster[2:29], mp[2:29]); names(meth)[names(meth) == "10"] <- "10A"; meth <- meth[pts]

## Fig 2C-style module average expression per sample
mod.avg <- sapply(pts, function(p) { s <- rownames(meta)[meta$pt == p]
  sapply(mods, function(g) mean(colMeans(lognorm[g, s, drop = FALSE]))) })

## hotspots
x.sf <- 11000 / 224; y.sf <- 11000 / 128
M <- lognorm[mods[["1"]], ]; M <- M / sqrt(rowSums(M^2) / (ncol(M) - 1))   # scale(center=FALSE): divide by RMS
gsum <- colSums(M)
thr <- quantile(gsum, 0.75)                                              # global top-quartile threshold
hot <- lapply(pts, function(p) {
  s <- rownames(meta)[meta$pt == p]; hs <- s[gsum[s] >= thr]
  pos <- meta[hs, c("x", "y")]
  nn <- RANN::nn2(pos, k = min(nrow(pos), 4), searchtype = "radius", radius = 2)$nn.idx
  adj <- matrix(0, nrow(nn), nrow(nn)); for (i in seq_len(nrow(nn))) adj[i, nn[i, ]] <- 1
  dimnames(adj) <- list(rownames(pos), rownames(pos))
  coms <- igraph::components(igraph::graph_from_adjacency_matrix(adj), mode = "strong")$membership
  tab <- table(coms)
  keep <- setdiff(names(tab), c(names(tab[tab < 3]), names(tab[tab > ceiling(0.1 * length(coms))])))
  areas <- vapply(keep, FUN.VALUE = numeric(1), function(h) { xy <- data.frame(x = pos[names(coms)[coms == as.integer(h)], "x"] * x.sf,
                                                      y = pos[names(coms)[coms == as.integer(h)], "y"] * y.sf)
    suppressWarnings(Polygon(xy[chull(xy), ], hole = FALSE))@area * 1e-6 })
  list(n_components = length(tab), areas = areas, spots = names(coms)[coms %in% as.integer(keep)], coms = coms)
}); names(hot) <- pts

summ <- data.frame(pt = pts, meth = meth[pts], n_spots = as.integer(table(meta$pt)[pts]),
  angio_avg = mod.avg["1", pts], immune_avg = mod.avg["4", pts],
  n_hotspot_components = sapply(hot, `[[`, "n_components"),
  n_hotspots_kept = sapply(hot, function(h) length(h$areas)),
  hotspot_scale_mean = sapply(hot, function(h) mean(sqrt(h$areas))))
summ$included_fig3C <- summ$n_hotspot_components > 15
scales <- do.call(rbind, lapply(pts, function(p) if (length(hot[[p]]$areas)) data.frame(pt = p, meth = meth[[p]], area_mm2 = hot[[p]]$areas, scale_mm = sqrt(hot[[p]]$areas))))
write.csv(summ, file.path(out, "primary_sample_summary.csv"), row.names = FALSE)
write.csv(scales, file.path(out, "primary_hotspot_scales_per_hotspot.csv"), row.names = FALSE)
saveRDS(list(hot = hot, meta = meta, gsum = gsum, thr = thr), file.path(out, "primary_hotspots.rds"))
print(summ[order(summ$meth), ], digits = 3, row.names = FALSE)

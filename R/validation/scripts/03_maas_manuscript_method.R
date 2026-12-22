## =========================================================
## Maas et al. validation cohort processed with the manuscript (primary-cohort) method
##   Data loading and QC: LylaAtta123/meningioma-spatial R/visium_read_data.r
##     (in-tissue spots; genes with >10 counts kept if kept in every sample; spots with >1000 counts)
##   Module averages: R/svg_modules_clean.ipynb (MT genes removed, library-size normalization to the
##     cohort-wide median, log10; module average = mean over spots of mean log expression of module genes)
##   Hotspots: R/svg_modules_clean.ipynb / angio_scale_robustness.ipynb (angiogenesis module genes scaled
##     across all spots, cohort-wide top-quartile threshold, k = 4 / radius 2 directed neighbor graph,
##     strongly connected components, 3 spots <= hotspot <= 10% of high spots, hull area -> sqrt = scale,
##     samples with <= 15 components excluded)
##   Normalization and threshold are computed across the 22 Maas samples together (not with the primary cohort).
## =========================================================
suppressPackageStartupMessages({ library(Matrix); library(hdf5r); library(RANN); library(igraph); library(sp) })
## Run from R/validation.
## Inputs: data/GSE313694_RAW/*_raw_feature_bc_matrix.h5 (GEO GSE313694), data/maas_positions/*_tissue_positions.csv
##         (from the GEO *_spatial.tar.gz files), ../objects/module_genes.csv, data/maas_methylation_classes.csv
raw.dir <- "data/GSE313694_RAW"
pos.dir <- "data/maas_positions"
out     <- "output/maas"; dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(out, showWarnings = FALSE, recursive = TRUE)

cls <- read.csv("data/maas_methylation_classes.csv", check.names = FALSE)
cls <- cls[grepl("^MNG_Sample", cls[[1]]), ]
heid <- setNames(cls[[2]], cls[[1]])
pts <- names(heid)

read_h5 <- function(f) {
  h <- H5File$new(f, mode = "r"); on.exit(h$close_all())
  g <- h[["matrix"]]; sh <- g[["shape"]]$read()
  m <- sparseMatrix(i = g[["indices"]]$read() + 1, p = g[["indptr"]]$read(), x = as.numeric(g[["data"]]$read()), dims = sh)
  rownames(m) <- g[["features/id"]]$read(); colnames(m) <- g[["barcodes"]]$read()
  list(m = m, sym = g[["features/name"]]$read())
}

## ---- pass 1: read, in-tissue, per-sample QC (visium_read_data.r) ----
## (two passes so that the whole-transcriptome matrices never sit in memory together)
g.thresh <- 10; c.thresh <- 1000
h5 <- function(p) list.files(raw.dir, pattern = paste0(p, "_raw_feature_bc_matrix.h5$"), full.names = TRUE)
in_tissue <- function(p, m) { pos <- read.csv(file.path(pos.dir, paste0(p, "_tissue_positions.csv")), row.names = 1)
  pos <- pos[pos$in_tissue == 1, ]; b <- intersect(rownames(pos), colnames(m)); list(b = b, pos = pos[b, ]) }
qc <- list(); gene.info <- NULL
for (p in pts) {
  r <- read_h5(h5(p)); if (is.null(gene.info)) gene.info <- data.frame(V1 = rownames(r$m), V2 = r$sym, row.names = rownames(r$m))
  it <- in_tissue(p, r$m); m <- r$m[, it$b]
  keepc <- it$b[Matrix::colSums(m) > c.thresh]
  qc[[p]] <- list(genes = rownames(m)[Matrix::rowSums(m) > g.thresh], cells = keepc,
                  meta = data.frame(pt = p, x = it$pos[keepc, "array_col"], y = it$pos[keepc, "array_row"], row.names = paste0(p, "_", keepc)),
                  n_in_tissue = length(it$b))
  message(p, ": ", length(it$b), " in-tissue spots, ", length(keepc), " pass QC"); rm(r, m); gc()
}
genes.keep <- Reduce(intersect, lapply(qc, `[[`, "genes"))
mt <- rownames(gene.info)[grepl("MT-", gene.info$V2)]
genes <- setdiff(genes.keep, mt)
mg <- read.csv("../objects/module_genes.csv", row.names = "X")
mods.all <- list(angio = na.omit(mg[, 1]), immune = na.omit(mg[, 7])); mods.all <- lapply(mods.all, function(g) g[g != ""])
mods <- lapply(mods.all, function(g) g[g %in% genes])
mod.genes <- unique(unlist(mods))

## ---- pass 2: library sizes (non-MT kept genes) and module-gene counts ----
ls <- c(); sub <- list()
for (p in pts) {
  r <- read_h5(h5(p)); m <- r$m[, qc[[p]]$cells]; colnames(m) <- paste0(p, "_", colnames(m))
  ls <- c(ls, Matrix::colSums(m[genes, ])); sub[[p]] <- m[mod.genes, ]; rm(r, m); gc()
}
meta <- do.call(rbind, unname(lapply(qc, `[[`, "meta"))); sub <- do.call(cbind, unname(sub))
stopifnot(identical(rownames(meta), colnames(sub)), identical(names(ls), colnames(sub)))
lognorm <- as.matrix(log10(t(t(sub) / ls) * median(ls) + 1))

mod.avg <- sapply(pts, function(p) { s <- rownames(meta)[meta$pt == p]
  sapply(mods, function(g) mean(colMeans(lognorm[g, s, drop = FALSE]))) })

## per-spot module scores for maps: sum of scaled expression (scale without centering, across all spots)
sc <- function(g) { M <- lognorm[g, ]; colSums(M / sqrt(rowSums(M^2) / (ncol(M) - 1))) }
angio.sum <- sc(mods$angio); immune.sum <- sc(mods$immune)

## ---- hotspots ----
x.sf <- 11000 / 224; y.sf <- 11000 / 128
thr <- quantile(angio.sum, 0.75)
hot <- lapply(pts, function(p) {
  s <- rownames(meta)[meta$pt == p]; hs <- s[angio.sum[s] >= thr]
  pos <- meta[hs, c("x", "y")]
  nn <- RANN::nn2(pos, k = min(nrow(pos), 4), searchtype = "radius", radius = 2)$nn.idx
  adj <- matrix(0, nrow(nn), nrow(nn)); for (i in seq_len(nrow(nn))) adj[i, nn[i, ]] <- 1
  dimnames(adj) <- list(rownames(pos), rownames(pos))
  coms <- igraph::components(igraph::graph_from_adjacency_matrix(adj), mode = "strong")$membership
  tab <- table(coms)
  keep <- setdiff(names(tab), c(names(tab[tab < 3]), names(tab[tab > ceiling(0.1 * length(coms))])))
  areas <- vapply(keep, FUN.VALUE = numeric(1), function(h) {
    sp_ <- names(coms)[coms == as.integer(h)]
    xy <- data.frame(x = pos[sp_, "x"] * x.sf, y = pos[sp_, "y"] * y.sf)
    suppressWarnings(Polygon(xy[chull(xy), ], hole = FALSE))@area * 1e-6 })
  list(n_components = length(tab), areas = areas, coms = coms[coms %in% as.integer(keep)])
}); names(hot) <- pts

choud <- c(`ben-2` = "Merlin-intact", `ben-1` = "Immune-enriched", `int-A` = "Hypermitotic", `int-B` = "Hypermitotic", `ben-3` = NA)
summ <- data.frame(pt = pts, heidelberg = heid[pts], choudhury_approx = unname(choud[heid[pts]]),
  n_spots = as.integer(table(meta$pt)[pts]), angio_avg = mod.avg["angio", pts], immune_avg = mod.avg["immune", pts],
  n_hotspot_components = sapply(hot, `[[`, "n_components"), n_hotspots_kept = sapply(hot, function(h) length(h$areas)),
  hotspot_scale_mm = sapply(hot, function(h) mean(sqrt(h$areas))))
summ$included_hotspot <- summ$n_hotspot_components > 15
summ$hotspot_scale_mm[!summ$included_hotspot] <- NA
scales <- do.call(rbind, lapply(pts, function(p) if (length(hot[[p]]$areas))
  data.frame(pt = p, heidelberg = heid[[p]], area_mm2 = hot[[p]]$areas, scale_mm = sqrt(hot[[p]]$areas))))
write.csv(summ, file.path(out, "maas_sample_summary_manuscript_method.csv"), row.names = FALSE)
write.csv(scales, file.path(out, "maas_hotspot_scales_per_hotspot_manuscript_method.csv"), row.names = FALSE)
saveRDS(list(meta = meta, angio.sum = angio.sum, immune.sum = immune.sum, thr = thr, hot = hot, heid = heid,
             n_module_genes = sapply(mods, length), n_module_genes_listed = sapply(mods.all, length)),
        file.path(out, "maas_spot_level.rds"))
cat("genes kept:", length(genes), " spots:", nrow(meta), " module genes found:", sapply(mods, length), "of", sapply(mods.all, length), "\n")
print(summ, digits = 3, row.names = FALSE)

## spot table for the MNG_Sample_17 example (Supplementary Figure 15; used by 05_mng17_gnn_regions.py)
d17 <- meta[meta$pt == "MNG_Sample_17", ]
d17$angio <- angio.sum[rownames(d17)]; d17$immune <- immune.sum[rownames(d17)]; d17$barcode <- rownames(d17)
dir.create(file.path(out, "mng17"), showWarnings = FALSE)
write.csv(d17, file.path(out, "mng17", "mng17_spots.csv"), row.names = FALSE)

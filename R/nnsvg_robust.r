## docker_slim
source('./../../my_utils/funcs_R/my_rutils.R')
source('helpers.R')
# source('ods.R')
library(irlba)
library(data.table)
library(Matrix)
library(RSpectra)
library(mgcv)
library(harmony)
library(ggplot2)
library(ggthemes)
library(MERINGUE)
library(RColorBrewer)
library(msigdbr)
library(fgsea)
library(UpSetR)
library(grid)
library(nnSVG)
# library(gplots)
htmp.col <- rev(colorRampPalette(brewer.pal(11, "RdBu"))(100))

visium.data <- readRDS('visium_all.rds')
gene.info <- readRDS('gene_info.rds')
counts <- visium.data$counts
meta <- visium.data$meta
pts <- unique(meta$pt)
pts <- c('16','22','3','7','17','18','25','27','8','9','23','24','28','4','5','6','11','21')
pts <- c('8','10A','10B','24')
pts <- c('10A')
table(meta$pt)
colnames(meta)
cells <- rownames(meta)
genes <- rownames(counts)

dim(counts)
dim(meta)

# options(repr.plot.width = 25, repr.plot.height = 5)
# par(mfrow = c(1,2))
# hist(log10(colSums(counts)), breaks = 50, main = 'spot total counts')
# hist(log10(rowSums(counts)), breaks = 50, main = 'gene total counts')


# remove mitochondrial genes
mt.genes <- rownames(gene.info)[grepl('MT-', gene.info$V2)]
genes <- setdiff(genes, mt.genes)
counts <- counts[genes,]
gene.info <- gene.info[genes,]
dim(counts)
dim(gene.info)

cpm <- t((t(counts)/colSums(counts))*median(colSums(counts)))
lognorm <- log10(cpm + 1)

# samples.split <- read.csv('../R/svg_robust_sample_split_hex_res69.csv', row.names = 1)
samples.split <- read.csv('../R/svg_robust_sample_split_square_res62.csv', row.names = 1)

xl <- range(meta[,'x'])
yl <- range(meta[,'y'])

set.seed(0)
svgs.robust <- list()

test.genes <- c(sample(genes, 9), gene.info[gene.info$V2=='VEGFA','V1'])

t0 <- Sys.time()

for (curr.pt in pts) {
    print(curr.pt)
    curr.pt.spots <- rownames(meta[meta$pt==curr.pt,])
    curr.pt.pos <- meta[curr.pt.spots, c('x','y')]

    curr.samples.split <- samples.split[samples.split$pt==curr.pt,]
    curr.pt.groups <- unique(curr.samples.split$group)

    t1 <- Sys.time()

    curr.pt.svgs <- list()

    for (curr.group in curr.pt.groups) {
        tg <- Sys.time()
        curr.group.spots <- curr.samples.split[curr.samples.split$group==curr.group, 'spot']
        curr.group.pos <- meta[curr.group.spots, c('x','y')]

        curr.lognorm <- lognorm[, curr.group.spots]
        # curr.lognorm <- curr.lognorm[test.genes,]

        curr.group.svgs <- tryCatch(nnSVG(curr.lognorm, spatial_coords = curr.group.pos), error = function(e) { next })
        curr.l <- 1/curr.group.svgs[,'phi']
        curr.group.svgs <- cbind(curr.group.svgs, l = curr.l)

        tx <- Sys.time()
        print(paste('Curr group time:', (tx-tg)))

        curr.pt.svgs[[curr.group]] <- curr.group.svgs
    }

    names(curr.pt.svgs) <- curr.pt.groups
    print(paste('Curr sample time:', (tx-t1)))
    svgs.robust[[curr.pt]] <- curr.pt.svgs
    saveRDS(curr.pt.svgs, file = paste0('../R/nn_svg_robust/square/nn_svg_robust_',curr.pt,'.rds'))
}

names(svgs.robust) <- pts
print(paste('Total time:', (tx-t0)))

# saveRDS(svgs.robust, file = 'menningioma_visium_nnSVGs_bootstrap_square_res62.rds')

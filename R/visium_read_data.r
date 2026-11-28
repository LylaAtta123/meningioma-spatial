## docker_slim
source('./../../my_utils/funcs_R/my_rutils.R')
source('ods.R')
library(irlba)
library(data.table)
library(Matrix)
library(RSpectra)
library(topicmodels)
library(STdeconvolve)
library(mgcv)
library(spacexr)

save.dir <- './read_in_check/'

data.dir <- './../data_visium_full/data/'
pts <- list.files(data.dir)
pts
length(pts)

n.to.read <- length(pts)
pts[seq(n.to.read)]

data <- lapply(pts[seq(n.to.read)], function(x) {
    list(
    m = readMM(paste0(data.dir, x, '/filtered_feature_bc_matrix/matrix.mtx.gz')), 
    b = as.character(read.table(paste0(data.dir, x, '/filtered_feature_bc_matrix/barcodes.tsv.gz'), sep = '\t')[,1]),
    f = read.table(paste0(data.dir, x, '/filtered_feature_bc_matrix/features.tsv.gz'), sep = '\t'),
    pos = read.csv(paste0(data.dir,x,'/tissue_positions.csv'), row.names = 1))
})
names(data) <- pts[seq(n.to.read)]

options(repr.plot.width=10, repr.plot.height=10)
par(mfrow = c(1,1))
for (i in pts[seq(n.to.read)]) {
    curr.pos <- data[[i]][['pos']][,c('array_row','array_col')]
    curr.in.tissue <- which(data[[i]][['pos']][,1]==1)
    pdf(paste0(save.dir,'raw/',i,'.pdf'), width = 6, height = 8)
    plot(curr.pos[curr.in.tissue,], pch = 16, cex = 0.5, main = i)
    dev.off()
}

##counts
counts <- lapply(data, function(curr.data) {
    print(dim(curr.data[['m']]))
    curr.data[['m']]
})
counts <- Reduce(cbind, counts)
dim(counts)
utils:::format.object_size(object.size(counts), "auto")


## append patient number to cell barcodes
## also start to make meta data
meta <- data.frame(pt = c(), x = c(), y = c())
data <- lapply(pts[seq(n.to.read)], function(curr.pt) {
    curr.data <- data[[curr.pt]]
    curr.counts <- curr.data[['m']]
    curr.b <- paste0(curr.pt,'_',curr.data[['b']])
    curr.pos <- curr.data[['pos']][,c('array_row','array_col')]
    
    curr.in.tissue <- which(curr.data[['pos']][,1]==1)
    curr.pos <- curr.pos[curr.in.tissue,]
    
    curr.meta <- data.frame(pt = rep(curr.pt, length(curr.data[['b']])), 
                            x = curr.pos$array_col, y = curr.pos$array_row)
    rownames(curr.meta) <- paste0(curr.pt, '_',rownames(curr.pos))
    print(dim(curr.counts))
    print(dim(curr.meta))
    
    meta <<- rbind(meta, curr.meta)
    list(
    m = curr.counts,
    b = curr.b,
    f = curr.data[['f']],
    pos = curr.pos)
    
})
names(data) <- pts[seq(n.to.read)]

##genes 
genes <- lapply(data, function(curr.data) {
    curr.f <- curr.data[['f']][,'V1']
#     print(length(curr.f))
    curr.f
})

# lapply(genes, function(x) {
#     print(identical(x, genes[[1]]))
# })

genes <- genes[[1]] ## feature names are identical across the data sets
head(genes)
length(genes)

gene.info <- data[[1]][['f']]
rownames(gene.info) <- gene.info[,'V1']
# saveRDS(gene.info, file = 'gene_info.rds')
head(gene.info)
dim(gene.info)

##cells
cells.counts <- unlist(lapply(data, function(curr.data) {
    curr.b <- curr.data[['b']]
#     print(length(curr.f))
    curr.b
}))
length(cells.counts)
sum(duplicated(cells.counts))
names(cells.counts) <- c()

colnames(counts) <- cells.counts
rownames(counts) <- genes

cells.pos <- rownames(meta)
length(cells.pos)
identical(cells.pos, cells.counts)

head(cells.counts)
head(cells.pos)

cells <- intersect(cells.pos, cells.counts)

counts <- as.matrix(counts[,cells])
meta <- meta[cells,]

# options(repr.plot.width=10, repr.plot.height=10)
# par(mfrow = c(2,2))
# for (i in pts[seq(n.to.read)]) {
#     curr.pos <- data[[i]][['pos']]
# #     curr.in.tissue <- which(data[[i]][['pos']][,1]==1)
#     pdf(paste0(save.dir,'in_tissue/',i,'.pdf'), width = 6, height = 8)
#     plot(curr.pos, pch = 16, cex = 0.5, main = paste("pt",i,":",nrow(curr.pos), "spots"))
#     dev.off()
# }

options(repr.plot.width=10, repr.plot.height=10)
par(mfrow = c(2,2))
for (i in pts[seq(n.to.read)]) {
    curr.cells <- rownames(meta[meta$pt == i,])
    curr.pos <- meta[curr.cells, c('x','y')]
    curr.counts <- counts[,curr.cells]
    curr.libsize <- log10(colSums(curr.counts)+1)
    curr.col.lib <- num2col(curr.libsize, start.col = 'blue', end.col = 'red')
# #     curr.in.tissue <- which(data[[i]][['pos']][,1]==1)
    pdf(paste0(save.dir,'libsize/',i,'.pdf'), width = 6, height = 8)
    plot(curr.pos, pch = 16, cex = 0.5, main = paste("pt",i,":",nrow(curr.pos), "spots"), col = curr.col.lib)
    dev.off()
}

options(repr.plot.width=8, repr.plot.height=5)
g.thresh <- 10
c.thresh <- 1000


pdf(paste0(save.dir,'all_counts_before.pdf'), width = 16, height = 8)
par(mfrow = c(1,2))
hist(log10(rowSums(counts)), breaks = 1000, main = 'total gene counts')
abline(v = log10(50), col = 'red')
hist(log10(colSums(counts)), breaks = 1000, main = 'total spot counts')
abline(v = log10(1000), col = 'red')
dev.off()


for (pt in pts[seq(n.to.read)]) {
    curr.cells <- rownames(meta[meta$pt==pt,])
    curr.counts <- counts[,curr.cells]
    
    pdf(paste0(save.dir,'cleanup/',pt,'_before.pdf'), width = 16, height = 8)
    par(mfrow = c(1,2))
    hist(log10(rowSums(curr.counts)), breaks = 1000, main = paste(pt, 'total gene counts'))
    abline(v = log10(g.thresh), col = 'red')
    hist(log10(colSums(curr.counts)), breaks = 1000, main = paste(pt, 'total spot counts'))
    abline(v = log10(c.thresh), col = 'red')
    dev.off()
    
    sum(rowSums(counts)>g.thresh)
    sum(colSums(counts)>c.thresh)
}

to.keep <- lapply(pts[seq(n.to.read)], function(p) {
    curr.cells <- rownames(meta[meta$pt == p,])
    curr.counts <- counts[,curr.cells]
    curr.genes.to.keep <- rownames(curr.counts)[rowSums(curr.counts)>g.thresh]
    curr.cells.to.keep <- colnames(curr.counts)[colSums(curr.counts)>c.thresh]
    list(cells = curr.cells.to.keep,
         genes = curr.genes.to.keep)
})
names(to.keep) <- pts[seq(n.to.read)]

cells.to.keep <- lapply(to.keep, function(x) {x[['cells']]})
sapply(cells.to.keep, length)
sapply(data, function(x) {nrow(x[['pos']])})

sapply(cells.to.keep, length)/sapply(data, function(x) {nrow(x[['pos']])})

genes.to.keep <- lapply(to.keep, function(x) {x[['genes']]})
sapply(genes.to.keep, length)

cells.to.keep <- Reduce(union, cells.to.keep)
length(cells.to.keep)
genes.to.keep <- Reduce(intersect, genes.to.keep)
length(genes.to.keep)

counts <- counts[genes.to.keep,]
counts <- counts[,cells.to.keep]
meta <- meta[cells.to.keep,]
cells <- cells.to.keep
genes <- genes.to.keep
dim(counts)
dim(meta)
length(cells)
length(genes)

options(repr.plot.width=8, repr.plot.height=5)
g.thresh <- 10
c.thresh <- 1000


pdf(paste0(save.dir,'all_counts_after.pdf'), width = 16, height = 8)
par(mfrow = c(1,2))
hist(log10(rowSums(counts)), breaks = 1000, main = 'total gene counts')
abline(v = log10(50), col = 'red')
hist(log10(colSums(counts)), breaks = 1000, main = 'total spot counts')
abline(v = log10(1000), col = 'red')
dev.off()


for (pt in pts[seq(n.to.read)]) {
    curr.cells <- rownames(meta[meta$pt==pt,])
    curr.counts <- counts[,curr.cells]
    
    pdf(paste0(save.dir,'cleanup/',pt,'_after.pdf'), width = 16, height = 8)
    par(mfrow = c(1,2))
    hist(log10(rowSums(curr.counts)), breaks = 1000, main = paste(pt, 'total gene counts'))
    abline(v = log10(g.thresh), col = 'red')
    hist(log10(colSums(curr.counts)), breaks = 1000, main = paste(pt, 'total spot counts'))
    abline(v = log10(c.thresh), col = 'red')
    dev.off()
    
    sum(rowSums(counts)>g.thresh)
    sum(colSums(counts)>c.thresh)
}

options(repr.plot.width=10, repr.plot.height=10)
par(mfrow = c(2,2))
for (i in pts[seq(n.to.read)]) {
    curr.cells <- rownames(meta[meta$pt == i,])
    curr.pos <- meta[curr.cells, c('x','y')]
    curr.counts <- counts[,curr.cells]
    curr.libsize <- log10(colSums(curr.counts)+1)
    curr.col.lib <- num2col(curr.libsize, start.col = 'blue', end.col = 'red')
# #     curr.in.tissue <- which(data[[i]][['pos']][,1]==1)
    pdf(paste0(save.dir,'in_tissue/',i,'.pdf'), width = 6, height = 8)
    plot(curr.pos, pch = 16, cex = 0.5, main = paste("pt",i,":",nrow(curr.pos), "spots"), col = curr.col.lib)
    dev.off()
}

dim(counts)
dim(meta)
head(meta)
dim(gene.info)

visium <- list(counts = counts, meta = meta, gene.info = gene.info)

saveRDS(visium, file = 'visium_all.rds')

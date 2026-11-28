test_all_genes <- function(gexp_A, gexp_B, test.alt='greater'){
    # rows = genes, columns = cells 
    # nrows(gexp_A) should be equal to nrows(gexp_B)
    n_genes <- nrow(gexp_A)
    pvals <- sapply(seq(n_genes), function(x) wilcox.test(gexp_A[x,], gexp_B[x,], alternative=test.alt)[['p.value']])
    names(pvals) <- rownames(gexp_A)
#     pvals <- pvals[order(pvals)]
    return(pvals)
}


test_all_genes_stats <- function(gexp_A, gexp_B, test.alt='greater'){
    # rows = genes, columns = cells 
    # nrows(gexp_A) should be equal to nrows(gexp_B)
    n_genes <- nrow(gexp_A)
    stats <- sapply(seq(n_genes), function(x) wilcox.test(gexp_A[x,], gexp_B[x,], alternative=test.alt)[['statistic']])
    names(stats) <- rownames(gexp_A)
#     pvals <- pvals[order(pvals)]
    return(stats)
}

find.cluster.de.genes <- function(gexp, cell.com, test.alt='two.sided'){
    ## one vs all DE genes via wilcox
    #gexp: rows=genes, columns=cells
    #com: named character vector of cluster memberships
    coms <- unique(cell.com)
    
    com.pvals <- lapply(coms, function(x) {
        curr.com.cells <- names(cell.com)[cell.com == x]
        curr.other.cells <- names(cell.com)[! cell.com == x]
        
        curr.com.gexp <- gexp[, curr.com.cells]
        curr.other.gexp <- gexp[, curr.other.cells]
        
        pvals <- test_all_genes(curr.com.gexp, curr.other.gexp, test.alt=test.alt)
        
        if (length(pvals)==0){
            pvals <- rep(NA, length(nrow(gexp)))
        }
        
        return(pvals)
    })
    
    com.pvals <- Reduce(cbind, com.pvals)
    rownames(com.pvals) <- rownames(gexp)
    colnames(com.pvals) <- coms
    
    return(com.pvals)
}

find.log.fold.change <- function(gexp, cell.com, log.fn){
    ## one vs all log fold change 
    #gexp: rows=genes, columns=cells
    #com: named character vector of cluster membershps 
    coms <- unique(cell.com)
    
    logfcs <- lapply(coms, function(x){
        curr.com.gexp <- data.frame(gexp[,cell.com==x])
        curr.other.gexp <- data.frame(gexp[,(!cell.com==x)])
        
        curr.com.means <- rowMeans(curr.com.gexp, na.rm = T)
        curr.other.means <- rowMeans(curr.other.gexp, na.rm = T)
        
#         curr.com.means <- sapply(seq(nrow(curr.com.gexp)), function(i) median(as.numeric(curr.com.gexp[i,])))
#         curr.other.means <- sapply(seq(nrow(curr.other.gexp)), function(i) median(as.numeric(curr.other.gexp[i,])))
        
#         print(head(curr.com.means))
#         print(head(curr.other.means))
        curr.lfc <- log.fn(curr.com.means) - log.fn(curr.other.means)
#         print(head(curr.lfc))
        
        curr.lfc
    })
    
    logfcs <- Reduce(cbind, logfcs)
    rownames(logfcs) <- rownames(logfcs)
    colnames(logfcs) <- coms
    
    return(logfcs)
}   
                    
find.DE.wilcox <- function(gexp, cell.com, test.alt='two.sided'){
    ## one vs all DE genes via wilcox
    #gexp: rows=genes, columns=cells
    #com: named character vector of cluster memberships
    coms <- unique(cell.com)
#     print(coms)
    
    com.stats <- lapply(coms, function(x) {
        print(x)
        curr.com.cells <- names(cell.com)[cell.com == x]
        curr.other.cells <- names(cell.com)[! cell.com == x]
        
        curr.com.gexp <- gexp[, curr.com.cells]
        curr.other.gexp <- gexp[, curr.other.cells]
        
        stats <- test_all_genes_stats(curr.com.gexp, curr.other.gexp, test.alt=test.alt)
        
        if (length(stats)==0){
            stats <- rep(NA, length(nrow(gexp)))
        }
        
        return(stats)
    })
    
    com.stats <- Reduce(cbind, com.stats)
    rownames(com.stats) <- rownames(gexp)
    colnames(com.stats) <- coms
    
    return(com.stats)
} 

## from PAGODA2 via MUDAN                    
getDifferentialGenes <- function(cd, cols, verbose=TRUE) {
  cm <- t(cd)

  ## match matrix rownames (cells) and group annotations
  if(!all(rownames(cm) %in% names(cols))) { warning("Cluster vector doesn't specify groups for all of the cells, dropping missing cells from comparison")}
  ## determine a subset of cells that's in the cols and cols[cell]!=NA
  valid.cells <- rownames(cm) %in% names(cols)[!is.na(cols)];
  if(!all(valid.cells)) {
    ## take a subset of the count matrix
    cm <- cm[valid.cells,]
  }
  ## reorder cols
  cols <- as.factor(cols[match(rownames(cm),names(cols))]);
  cols <- as.factor(cols);

  if(verbose) {
    print(paste0("Running differential expression with ",length(levels(cols))," clusters ... "))
  }

  ## modified from pagoda2
  # run wilcoxon test comparing each group with the rest
  # calculate rank per column (per-gene) average rank matrix
  xr <- apply(cm, 2, function(foo) {
    #foo[foo==0] <- NA
    bar <- rank(foo)
    #bar[is.na(foo)] <- 0
    bar[foo==0] <- 0
    bar
  }); rownames(xr) <- rownames(cm)
  ##xr <- sparse_matrix_column_ranks(cm);

  # calculate rank sums per group
  grs <- do.call(rbind, lapply(levels(cols), function(g) Matrix::colSums(xr[cols==g,])))
  rownames(grs) <- levels(cols); colnames(grs) <- colnames(xr)
  ##grs <- colSumByFac(xr,as.integer(cols))[-1,,drop=F]

  # calculate number of non-zero entries per group
  gnzz <- do.call(rbind, lapply(levels(cols), function(g) Matrix::colSums(xr[cols==g,]>0)))
  rownames(gnzz) <- levels(cols); colnames(gnzz) <- colnames(xr)
  #xr@x <- numeric(length(xr@x))+1
  #gnzz <- colSumByFac(xr,as.integer(cols))[-1,,drop=F]

  #group.size <- as.numeric(tapply(cols,cols,length));
  #group.size <- as.numeric(tapply(cols,cols,length))[1:nrow(gnzz)]; group.size[is.na(group.size)]<-0; # trailing empty levels are cut off by colSumByFac
  group.size <- as.numeric(table(cols))

  # add contribution of zero entries to the grs
  gnz <- (group.size-gnzz)

  # rank of a 0 entry for each gene
  #zero.ranks <- (nrow(xr)-diff(xr@p)+1)/2 # number of total zero entries per gene
  zero.ranks <- apply(cm, 2, function(foo) {
    bar <- rank(foo)
    bar[foo==0][1]
  })
  ustat <- t((t(gnz)*zero.ranks)) + grs - group.size*(group.size+1)/2

  # standardize
  n1n2 <- group.size*(nrow(cm)-group.size);
  # usigma <- sqrt(n1n2*(nrow(cm)+1)/12) # without tie correction
  # correcting for 0 ties, of which there are plenty
  #usigma <- sqrt(n1n2*(nrow(cm)+1)/12)
  usigma <- sqrt((nrow(cm) +1 - (gnz^3 - gnz)/(nrow(cm)*(nrow(cm)-1)))*n1n2/12)
  # standardized U value- z score
  x <- t((ustat - n1n2/2)/usigma);

  # correct for multiple hypothesis
  x <- matrix(qnorm(bh.adjust(pnorm(as.numeric(abs(x)), lower.tail = FALSE,
                                    log.p = TRUE), log = TRUE), lower.tail = FALSE, log.p = TRUE),
              ncol = ncol(x)) * sign(x)
  rownames(x) <- colnames(cm)
  colnames(x) <- levels(cols)[1:ncol(x)]

  # add fold change information
  log.gene.av <- log2(Matrix::colMeans(cm));
  group.gene.av <- do.call(rbind, lapply(levels(cols), function(g) Matrix::colSums(cm[cols==g,]>0))) / (group.size+1);
  log2.fold.change <- log2(t(group.gene.av)) - log.gene.av;
  # fraction of cells expressing
  f.expressing <- t(gnzz / group.size);
  max.group <- max.col(log2.fold.change)

  if(verbose) {
    print("Summarizing results ... ")
  }

  ## summarize
  ds <- lapply(1:ncol(x),function(i) {
    r <- data.frame(Z=x[,i],M=log2.fold.change[,i],highest=max.group==i,fe=f.expressing[,i])
    rownames(r) <- rownames(x)
    r
  })
  names(ds)<-colnames(x)

  return(ds)
} 


## from mudan
## diff genes from getDifferentialGenes                                         
getMarkerGenes <- function(mat, com, diffGenes = NULL, upregulated.only=TRUE, z.threshold=3, auc.threshold=0.5, fe.threshold=0.5, M.threshold=0.1, verbose=TRUE, ncores=1) {

  if(is.null(diffGenes)) {
    ds <- getDifferentialGenes(mat, com)
  } else {
    ds <- diffGenes
  }

  if(upregulated.only) {
    dg <- unique(unlist(lapply(ds, function(x) rownames(x)[x$Z>z.threshold])))
  } else {
    dg <- unique(unlist(lapply(ds, function(x) rownames(x)[abs(x$Z)>z.threshold])))
  }
  dg <- intersect(dg, rownames(mat))
  mat <- mat[dg,]

  ## get info
  df.info <- df.list <- getClusterGeneInfo(mat, com, verbose, ncores)

  ## filter
  genes <- lapply(df.list, function(df) {
    if(upregulated.only) {
      df <- df[df$z.score > z.threshold,]
    } else {
      df <- df[abs(df$z.score) > z.threshold,]
    }
    df <- df[df$marker.auc > auc.threshold,]
    df <- df[df$fe > fe.threshold,]
    df <- df[df$M > M.threshold,]
    return(rownames(df))
  })
  names(genes) <- names(df.list)

  return(list(
    genes=genes,
    info=df.info
  ))
}

markerAuc <- function(x, y) {
  pred <- ROCR::prediction(
    predictions = c(x, y),
    labels = c(rep(x = 1, length(x)), rep(x = 0, length(y))),
    label.ordering = 0:1
  )
  perf <- ROCR::performance(pred, measure = "auc")
  auc <- perf@y.values[[1]]
  return(auc)
}

                               
getClusterGeneInfo <- function(mat, com, verbose=FALSE, ncores=10) {

  if(class(com)!='factor') {
    com <- factor(com)
  }
  if(!all(colnames(mat) %in% names(com))) { warning("cluster vector doesn't specify groups for all of the cells, dropping missing cells from comparison")}
  ## determine a subset of cells that's in the cols and cols[cell]!=NA
  valid.cells <- colnames(mat) %in% names(com)[!is.na(com)]
  if(!all(valid.cells)) {
    ## take a subset of the count matrix
    mat <- mat[, valid.cells]
  }
  ## reorder cols
  cols <- com
  cols <- as.factor(cols[match(colnames(mat),names(cols))])
  cols <- as.factor(cols)

  ## run simple wilcoxon test comparing each group with the rest
  diffgenes <- lapply(levels(cols), function(g) {
    if(verbose) {
      print(paste0("Testing group ", g, " ... "))
    }

    x <- mat[,cols==g]
    y <- mat[,cols!=g]

    ## aucs and pvalues
    aucs.pvs <- parallel::mclapply(seq_len(nrow(x)), function(i) {
      auc <- markerAuc(x[i,], y[i,])
      pv <- wilcox.test(x[i,], y[i,], alternative="greater")$p.value
      return(list(auc, pv))
    }, mc.cores=ncores)
    aucs <- sapply(aucs.pvs, function(x) x[[1]])
    pvs <- sapply(aucs.pvs, function(x) x[[2]])

    ## assess average fold change
    xm <- rowMeans(x)
    ym <- rowMeans(y)
    fc <- log2(xm/ym)
    ## percent expressing
    pe <- rowSums(x>0)/ncol(x)
    ## z-score
    zs <- abs(qnorm(1 - (pvs/2), lower.tail=FALSE))*sign(fc)

    ## store p value
    df <- data.frame(p.value=pvs, marker.auc=aucs, log2.fold.change=fc, percent.expressing=pe, z.score=zs)
    rownames(df) <- rownames(mat)

    return(df)
  })
  names(diffgenes) <- levels(cols)

  return(diffgenes)
}                                         
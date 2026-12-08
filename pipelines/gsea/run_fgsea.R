# Usage: Rscript run_fgsea.R ranks.json sets.json minSize out.json [keyfilter]
suppressMessages({library(fgsea);library(jsonlite);library(BiocParallel)})
a <- commandArgs(TRUE)
ranks <- fromJSON(a[1], simplifyVector=FALSE); sets <- lapply(fromJSON(a[2]), as.character)
minS <- as.integer(a[3]); flt <- if (length(a)>=5) a[5] else ""
keys <- names(ranks); if (nzchar(flt)) keys <- keys[grepl(flt, keys)]
res <- list()
for (k in keys) {
  st <- unlist(ranks[[k]]); st <- st[!is.na(st)]
  set.seed(42)
  r <- suppressWarnings(fgsea(sets, st, minSize=minS, maxSize=500, eps=0, BPPARAM=SerialParam()))
  na <- is.na(r$pval)
  if (any(na)) {  # multilevel fails for some large sets with unbalanced statistics -> simple permutation fallback
    set.seed(42)
    rs <- suppressWarnings(fgseaSimple(sets[r$pathway[na]], st, nperm=100000, minSize=minS, maxSize=500, BPPARAM=SerialParam()))
    m <- match(r$pathway[na], rs$pathway)
    r$pval[na] <- rs$pval[m]; r$NES[na] <- rs$NES[m]
    r$padj <- p.adjust(r$pval, method="BH")
  }
  r <- r[order(r$pathway)]
  res[[k]] <- lapply(seq_len(nrow(r)), function(i) list(id=r$pathway[i], n=r$size[i],
      es=round(r$ES[i],4), nes=round(r$NES[i],4), p=signif(r$pval[i],4), padj=signif(r$padj[i],4)))
}
write(toJSON(res, auto_unbox=TRUE, digits=NA), a[4])
cat("done", length(res), "\n")

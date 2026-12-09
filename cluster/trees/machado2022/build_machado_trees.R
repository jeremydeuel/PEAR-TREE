suppressMessages({library(ape); library(phangorn)})
a <- commandArgs(TRUE); inf <- a[1]; outdir <- a[2]
d <- read.delim(gzfile(inf), stringsAsFactors=FALSE)
for (dn in c("tonsilPS","tonsilMS","stemcellCB2")) {
  x <- d[d$donor==dn,]
  m <- table(x$ID, x$sample) > 0
  storage.mode(m) <- "integer"
  cat("\n==", dn, "samples", ncol(m), "muts", nrow(m), "\n")
  print(table(rowSums(m)))
  sh <- m[rowSums(m) > 1 & rowSums(m) < ncol(m), , drop=FALSE]
  # pairwise compatibility (four-gamete with all-zero root => nested or disjoint)
  bad <- 0
  if (nrow(sh) > 1) for (i in 1:(nrow(sh)-1)) for (j in (i+1):nrow(sh)) {
    ab <- sum(sh[i,]&sh[j,]); if (ab>0 && ab<sum(sh[i,]) && ab<sum(sh[j,])) bad <- bad+1 }
  cat("shared informative:", nrow(sh), " incompatible pairs:", bad, "\n")
  mm <- cbind(m, zeros=0L)
  ph <- phyDat(t(mm), type="USER", levels=c(0,1))
  set.seed(1)
  tr <- pratchet(ph, trace=0, all=FALSE, minit=50, maxit=500)
  if (inherits(tr,"multiPhylo")) tr <- tr[[1]]
  tr <- root(tr, "zeros", resolve.root=TRUE)
  tr <- acctran(tr, ph)
  cat("parsimony score", parsimony(tr, ph), " (min possible = n muts =", nrow(m), ")\n")
  tr <- drop.tip(tr, "zeros")
  tr <- di2multi(tr, tol=1e-8); tr$node.label <- NULL
  cat("tips", Ntip(tr), "internal nodes", tr$Nnode, " total branch length", sum(tr$edge.length), "\n")
  cat("tip heights:", paste(sprintf("%s=%d", tr$tip.label, round(node.depth.edgelength(tr)[1:Ntip(tr)])), collapse=" "), "\n")
  write.tree(tr, file.path(outdir, paste0(dn, ".tree")))
}

#!/usr/bin/env Rscript
# =============================================================================
# cluster/trees/mouse_supertrees.R — one Newick "super-tree" per mouse for the hsc pipeline.
#
#   Rscript cluster/trees/mouse_supertrees.R <ALL_TREES.RDS> <all_colonies.txt> <outdir>
#
# Input: ALL_TREES.RDS of the JAK2/HNRNPA1 mouse paper (74 ape phylo trees, tip labels = colony
# suffixes, `zeros` = root outgroup) and the old run's all_colonies.txt (BAM file names, used to
# name the colon crypts and to check every tip has a BAM).
#
# Per mouse the LARGEST combined tree is taken (HSC + MPP [+ LSK]):
#   MD7180 combined_HSC_MPP_LSK_added, MD7181/2 combined_HSC_MPP_LSK, MD7183-5 combined_HSC_MPP,
#   MD7673-7/7693-5 HSC_MPP_combined, MD7678-92 HSC only.
# MD7180-7182 also have colon crypts, but only in <m>_ColonCrypts_50HSCs (crypts + 50 HSCs, all 50 of
# which are tips of the combined tree). Each crypt-only clade is grafted onto the combined tree where
# it sits in the 50-HSC tree: on the path from the root to the MRCA (in the combined tree) of the HSCs
# it groups with, at the depth (SNVs) where it joins them; its own subtree and stem are kept.
# The crypts join at 2-9 SNVs (embryonic), so the graft point is well defined.
#
# Output: <outdir>/<mouse>.tree (full sample names: MD7180 + `mj`; crypts MX7180sj_lo0001 ...) and
# <outdir>/summary.tsv.
# =============================================================================
suppressMessages({ library(ape); library(phytools) })
a <- commandArgs(TRUE); stopifnot(length(a) == 3)
x <- readRDS(a[1]); bams <- sub("\\.sample\\.dupmarked\\.bam$", "", readLines(a[2])); out <- a[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)

pick <- c(MD7180 = "MD7180_combined_HSC_MPP_LSK_added", MD7181 = "MD7181_combined_HSC_MPP_LSK",
          MD7182 = "MD7182_combined_HSC_MPP_LSK", MD7183 = "MD7183_combined_HSC_MPP",
          MD7184 = "MD7184_combined_HSC_MPP", MD7185 = "MD7185_combined_HSC_MPP")
for (m in sprintf("MD%d", 7673:7695)) {
  pick[m] <- if (paste0(m, "_HSC_MPP_combined") %in% names(x)) paste0(m, "_HSC_MPP_combined") else paste0(m, "_HSC")
}
crypt_prefix <- c(MD7180 = "MX7180sj_", MD7181 = "MX7181tx_", MD7182 = "MX7182sb_")

drop_zeros <- function(t) if ("zeros" %in% t$tip.label) drop.tip(t, "zeros") else t

graft_crypts <- function(B, C) {
  cr <- setdiff(grep("lo0", C$tip.label, value = TRUE), B$tip.label)
  C <- drop_zeros(C); dC <- node.depth.edgelength(C); nC <- length(C$tip.label)
  parent <- function(tr, n) tr$edge[tr$edge[, 2] == n, 1]
  done <- character(0)
  for (c in cr) {
    if (c %in% done) next
    # climb from the crypt until the clade holds an HSC; r = last crypt-only node, n = join node
    r <- which(C$tip.label == c); n <- parent(C, r)
    repeat {
      tl <- extract.clade(C, n)$tip.label
      if (any(!(tl %in% cr))) break
      r <- n; n <- parent(C, n)
    }
    S <- setdiff(extract.clade(C, n)$tip.label, cr)
    if (r <= nC) {   # a single crypt: one-tip tree, its whole branch below the join node
      sub <- list(edge = matrix(c(2L, 1L), 1), edge.length = dC[r] - dC[n], Nnode = 1L, tip.label = C$tip.label[r])
      class(sub) <- "phylo"; sub$root.edge <- 0
    } else {         # a crypt-only clade: its subtree, stem = branch from the join node to its root
      sub <- extract.clade(C, r); sub$root.edge <- dC[r] - dC[n]
    }
    # attachment in B: on the root -> MRCA_B(S) path, at depth dC[n] (clamped to that path)
    dB <- node.depth.edgelength(B); nB <- length(B$tip.label)
    M <- if (length(S) == 1) which(B$tip.label == S) else getMRCA(B, S)
    at <- min(dC[n], dB[M]); v <- M
    while (v != nB + 1 && dB[parent(B, v)] > at) v <- parent(B, v)
    pos <- if (v == nB + 1) 0 else dB[v] - at
    B <- bind.tree(B, sub, where = v, position = pos)
    done <- c(done, sub$tip.label)
  }
  B
}

rows <- list()
for (m in names(pick)) {
  B <- drop_zeros(x[[pick[m]]]); src <- pick[m]; ncr <- 0
  B$tip.label <- paste0(m, B$tip.label)
  if (m %in% names(crypt_prefix)) {
    C <- x[[paste0(m, "_ColonCrypts_50HSCs")]]
    is_cr <- grepl("^lo0", C$tip.label)
    C$tip.label[is_cr] <- paste0(crypt_prefix[m], C$tip.label[is_cr])
    C$tip.label[!is_cr & C$tip.label != "zeros"] <- paste0(m, C$tip.label[!is_cr & C$tip.label != "zeros"])
    n0 <- length(B$tip.label)
    B <- graft_crypts(B, C)
    ncr <- length(B$tip.label) - n0; src <- paste0(src, " + ", m, "_ColonCrypts_50HSCs crypts")
  }
  stopifnot(!anyDuplicated(B$tip.label))
  nobam <- setdiff(B$tip.label, bams)
  write.tree(B, file.path(out, paste0(m, ".tree")))
  rows[[m]] <- data.frame(mouse = m, source = src, tips = length(B$tip.label), crypts = ncr,
                          tips_without_bam = length(nobam), example_missing = paste(head(nobam, 3), collapse = ","))
}
s <- do.call(rbind, rows); write.table(s, file.path(out, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(s, row.names = FALSE)

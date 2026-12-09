suppressMessages(library(ape)); a <- commandArgs(TRUE)
for (d in c("PD26636","PD37585","PD49348","PD52209","PD52230","PD54846")) {
  tr <- read.tree(file.path(a[1], paste0("fig2.", d, ".raw.nwk")))
  tr <- drop.tip(tr, grep("^root", tr$tip.label, value=TRUE))
  tr$edge.length <- NULL
  short <- !grepl("^PD", tr$tip.label)
  tr$tip.label[short] <- paste0(substr(d, 1, 5), tr$tip.label[short])
  stopifnot(all(startsWith(tr$tip.label, d)), !anyDuplicated(tr$tip.label))
  cat(d, "tips", Ntip(tr), "nodes", tr$Nnode, head(tr$tip.label, 3), "\n")
  write.tree(tr, file.path(a[2], paste0(d, ".tree")))
}

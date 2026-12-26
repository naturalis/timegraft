# VPD, Rao's D and Dnn of samples, with intervals over the replicate trees of a timegraft run (#65).
#
#   Rscript examples/sample_diversity.R FOLDER [OUT]
#
# FOLDER holds the results of `python -m timegraft.sample_pd ... --trees`: point.tre, replicates.tre, sample_tips.tsv
# and replicates.tsv.gz. OUT (default FOLDER/diversity_r.tsv) has the columns of diversity.tsv, and must not exist.
# Needs the package ape (conda-forge: r-ape). The test compares the values with those of picante and vegan.
#
# metric         what it is                                                                     distance
# vpd            variance of the distances between the tips of a sample, each tip once          path between tips
#                (as Lambda+ of vegan::taxondive: divided by the number of pairs)
# rao_d          Rao's quadratic entropy: the mean distance between two reads of a sample       age of the common
#                drawn at random (Dkk of picante::raoD)                                         ancestor (half the path)
# rao_h          Rao's dissimilarity of two samples (H of picante::raoD)                        idem
# dnn            mean distance of a tip to the nearest tip of the other sample                  path between tips
#                (picante::comdistnt)
# dnn_weighted   the same, weighted by abundance                                                path between tips
#
# All in Ma (vpd in Ma^2). A sample with one tip has no vpd (NA). MPD is computed too, and compared with the values
# that timegraft wrote for every replicate: if they differ, the trees and the table do not belong together.
#
# Unlike PD, UniFrac and PhyloSor, none of these depends on the path from the samples to the root of the whole tree.

suppressPackageStartupMessages(library(ape))

# the path lengths between the tips of a tree in Newick, in the order of ``tips``
distances <- function(newick, tips) {
  if (length(tips) == 1) return(matrix(0, 1, 1, dimnames = list(tips, tips)))      # which ape does not read
  d <- cophenetic(read.tree(text = newick))
  name <- rownames(d)             # ape keeps the quotes that Newick puts around names such as BOLD:AAA0001
  quoted <- grepl("^'.*'$", name)
  name[quoted] <- gsub("''", "'", gsub("^'|'$", "", name[quoted]))
  if (!setequal(name, tips)) stop("the tips of a tree are not those of sample_tips.tsv")
  dimnames(d) <- list(name, name)
  d[tips, tips]
}

# d: distances between tips; comm: a row per sample, a column per tip, in the same order. The packages compute the same
# pair by pair, which takes long for a hundred trees; and picante::raoD refuses trees that are ultrametric but for rounding
measures <- function(d, comm) {
  p <- comm / rowSums(comm)
  pairwise <- lapply(rownames(comm), function(s) {
    m <- d[comm[s, ] > 0, comm[s, ] > 0, drop = FALSE]
    m[lower.tri(m)]
  })
  average <- function(x) if (length(x)) mean(x) else NA
  rao <- p %*% (d / 2) %*% t(p)
  h <- rao - outer(diag(rao), diag(rao), "+") / 2
  # from every tip (row) to the nearest tip of every sample (column)
  near <- sapply(rownames(comm), function(s) do.call(pmin, asplit(d[, comm[s, ] > 0, drop = FALSE], 2)))
  near <- matrix(near, ncol = nrow(comm))
  present <- (comm > 0) + 0
  dnn <- present %*% near
  dnn <- (dnn + t(dnn)) / outer(rowSums(present), rowSums(present), "+")
  weighted <- p %*% near
  weighted <- (weighted + t(weighted)) / 2
  one <- function(metric, value) data.frame(metric, sample = rownames(comm), sample_b = "", value)
  two <- function(metric, m) {
    at <- which(upper.tri(m), arr.ind = TRUE)
    data.frame(metric, sample = rownames(comm)[at[, 1]], sample_b = rownames(comm)[at[, 2]], value = m[at])
  }
  alpha <- rbind(one("mpd", sapply(pairwise, average)),
                 one("vpd", sapply(pairwise, function(x) average((x - average(x))^2))),
                 one("rao_d", diag(rao)))
  if (nrow(comm) < 2) return(alpha)
  rbind(alpha, two("rao_h", h), two("dnn", dnn), two("dnn_weighted", weighted))
}

check_mpd <- function(ours, theirs, replicates) {
  theirs <- theirs[theirs$metric == "mpd", ]
  numbers <- unique(theirs$replicate)          # in the order of replicates.tre
  if (length(numbers) != replicates) stop("replicates.tre and replicates.tsv.gz do not have the same replicates")
  theirs <- theirs$value[match(paste(numbers[ours$replicate], ours$sample), paste(theirs$replicate, theirs$sample))]
  same <- ifelse(is.na(ours$value) | is.na(theirs), is.na(ours$value) & is.na(theirs),
                 abs(ours$value - theirs) <= 1e-4 * pmax(1, abs(theirs)))
  if (!all(same)) stop("MPD differs from timegraft's in ", sum(!same), " of ", length(same), " values")
}

main <- function(folder, out = file.path(folder, "diversity_r.tsv")) {
  if (file.exists(out)) stop(out, " exists")
  read <- function(name) read.delim(file.path(folder, name), quote = "", comment.char = "", check.names = FALSE,
                                    colClasses = c(sample = "character"))
  tips <- read("sample_tips.tsv")
  if (!nrow(tips)) stop("no sample has a tip in the tree")
  comm <- unclass(xtabs(abundance ~ sample + unit_id, tips))
  attr(comm, "call") <- NULL
  on <- function(newick) measures(distances(newick, colnames(comm)), comm)
  point <- on(readLines(file.path(folder, "point.tre"))[1])
  trees <- readLines(file.path(folder, "replicates.tre"))                      # one per line
  values <- lapply(trees, on)
  mpd <- do.call(rbind, lapply(seq_along(values), function(i)
    cbind(values[[i]][values[[i]]$metric == "mpd", ], replicate = i)))
  check_mpd(mpd, read("replicates.tsv.gz"), length(trees))
  values <- matrix(sapply(values, function(v) v$value), nrow = nrow(point))      # a row per measure, a column per tree
  q <- apply(values, 1, function(v) if (all(is.na(v))) rep(NA, 3) else quantile(v, c(0.5, 0.025, 0.975), na.rm = TRUE))
  table <- data.frame(point[c("metric", "sample", "sample_b")], signif(data.frame(point = point$value,
                      median = q[1, ], lower = q[2, ], upper = q[3, ]), 6), replicates = rowSums(!is.na(values)))
  write.table(table[table$metric != "mpd", ], out, sep = "\t", quote = FALSE, row.names = FALSE)
  message(length(trees), " replicates, ", nrow(comm), " samples, ", ncol(comm), " tips; MPD agrees. Written: ", out)
}

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 1:2) stop("usage: Rscript sample_diversity.R FOLDER [OUT]")
do.call(main, as.list(args))

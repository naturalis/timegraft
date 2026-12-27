# VPD, Rao's D and Dnn of samples, with intervals over the replicate trees of a timegraft run (#65).
#
#   Rscript examples/sample_diversity.R FOLDER [OUT]
#
# FOLDER holds the results of `python -m timegraft.sample_pd ... --trees`: point.tre, replicates.tre, sample_tips.tsv,
# diversity.tsv and replicates.tsv.gz; or one of the folders in mode_trees, with --modes. OUT (default
# FOLDER/diversity_r.tsv) has the columns of diversity.tsv. The values on every replicate go next to it, in a file with
# _replicates.tsv.gz for .tsv (diversity_r_replicates.tsv.gz) and the columns of replicates.tsv.gz. Neither may exist.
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
# that timegraft wrote for the point tree and every replicate: if they differ, the trees and the tables do not belong
# together. That they agree is a sanity check and no proof, as other trees can have the same MPD, and a sample with one
# tip has none.
#
# The distances between all tips of all samples are held at once: memory grows with the square of their number (0.8 GB
# per copy for 10,000 tips, and there are a few copies), and so does the time.
#
# Unlike PD, UniFrac and PhyloSor, none of these depends on the path from the samples to the root of the whole tree.

suppressPackageStartupMessages(library(ape))

# the path lengths between the tips of a tree in Newick, in the order of ``tips``
distances <- function(newick, tips) {
  one <- "^('([^']|'')+'|[^][(){}:;,'[:space:]]+)(:[0-9.eE+-]+)?;$"      # a tree of one tip, which ape does not read
  if (grepl(one, trimws(newick))) {
    d <- matrix(0, 1, 1)
    name <- sub(one, "\\1", trimws(newick))
  } else {
    tree <- read.tree(text = newick)
    if (is.null(tree)) stop("a tree is not valid Newick")
    d <- cophenetic(tree)
    name <- rownames(d)
  }
  quoted <- grepl("^'.*'$", name)          # ape keeps the quotes that Newick puts around names such as BOLD:AAA0001
  name[quoted] <- gsub("''", "'", gsub("^'|'$", "", name[quoted]))
  if (anyDuplicated(name) || !setequal(name, tips)) stop("the tips of a tree are not those of sample_tips.tsv")
  dimnames(d) <- list(name, name)
  d[tips, tips, drop = FALSE]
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

# ours: data frame of tree, sample and value; theirs: the same of timegraft, which must have the same trees and samples
check_mpd <- function(ours, theirs, where) {
  key <- function(x) paste(x$tree, x$sample, sep = "\t")
  if (anyDuplicated(key(theirs)) || !setequal(key(ours), key(theirs)))
    stop(where, " does not have one MPD for every tree and sample")
  theirs <- theirs$value[match(key(ours), key(theirs))]
  same <- ifelse(is.na(ours$value) | is.na(theirs), is.na(ours$value) & is.na(theirs),
                 abs(ours$value - theirs) <= 1e-4 * pmax(1, abs(theirs)))
  if (!all(same)) stop("MPD differs from timegraft's in ", sum(!same), " of ", length(same), " values of ", where)
}

# numbers as timegraft writes them: nothing or nan where there is none
number <- function(text, where) {
  none <- text == "" | tolower(text) == "nan"
  value <- suppressWarnings(as.numeric(ifelse(none, "0", text)))
  if (!all(is.finite(value))) stop(where, " has a value that is no number")
  ifelse(none, NA, value)
}

main <- function(folder, out = file.path(folder, "diversity_r.tsv")) {
  every <- paste0(sub("\\.tsv$", "", out), "_replicates.tsv.gz")
  for (path in c(out, every)) if (file.exists(path)) stop(path, " exists")
  # all as text, as a sample may be called NA and a tip 001
  read <- function(name) read.delim(file.path(folder, name), quote = "", comment.char = "", check.names = FALSE,
                                    colClasses = "character", na.strings = character())
  mpd_of <- function(name, column, tree) {
    x <- read(name)
    x <- x[x$metric == "mpd", ]
    data.frame(tree = if (is.null(tree)) x$replicate else rep(tree, nrow(x)), sample = x$sample,
               value = number(x[[column]], name))
  }
  tips <- read("sample_tips.tsv")
  if (!nrow(tips)) stop("no sample has a tip in the tree")
  if (anyDuplicated(tips[c("sample", "unit_id")])) stop("sample_tips.tsv has a tip twice for a sample")
  amount <- number(tips$abundance, "sample_tips.tsv")
  if (anyNA(amount) || any(amount <= 0)) stop("sample_tips.tsv has an abundance that is not above 0")
  samples <- unique(tips$sample)          # in the order of the file, which is that of the pairs in diversity.tsv
  names <- unique(tips$unit_id)
  comm <- matrix(0, length(samples), length(names), dimnames = list(samples, names))
  comm[cbind(match(tips$sample, samples), match(tips$unit_id, names))] <- amount

  on <- function(newick) measures(distances(newick, names), comm)
  mpd <- function(values, tree) cbind(values[values$metric == "mpd", c("sample", "value")], tree = tree)
  point <- readLines(file.path(folder, "point.tre"))
  if (length(point) != 1) stop("point.tre does not hold one tree")
  point <- on(point)
  check_mpd(mpd(point, "point"), mpd_of("diversity.tsv", "point", "point"), "diversity.tsv")
  trees <- readLines(file.path(folder, "replicates.tre"))                      # one per line
  theirs <- mpd_of("replicates.tsv.gz", "value", NULL)
  replicates <- unique(theirs$tree)                                            # in the order of replicates.tre
  if (length(replicates) != length(trees)) stop("replicates.tre and replicates.tsv.gz do not have the same replicates")
  values <- lapply(trees, on)
  check_mpd(do.call(rbind, Map(mpd, values, replicates)), theirs, "replicates.tsv.gz")
  values <- matrix(sapply(values, function(v) v$value), nrow = nrow(point))      # a row per measure, a column per tree
  q <- apply(values, 1, function(v) if (all(is.na(v))) rep(NA, 3) else quantile(v, c(0.5, 0.025, 0.975), na.rm = TRUE))
  table <- data.frame(point[c("metric", "sample", "sample_b")], signif(data.frame(point = point$value,
                      median = q[1, ], lower = q[2, ], upper = q[3, ]), 6), replicates = rowSums(!is.na(values)))
  long <- data.frame(point[rep(seq_len(nrow(point)), length(replicates)), c("metric", "sample", "sample_b")],
                     replicate = rep(replicates, each = nrow(point)), value = signif(as.vector(values), 10))
  handle <- gzfile(every, "w")
  write.table(long[long$metric != "mpd", ], handle, sep = "\t", quote = FALSE, row.names = FALSE)
  close(handle)
  write.table(table[table$metric != "mpd", ], out, sep = "\t", quote = FALSE, row.names = FALSE)
  message(length(trees), " replicates, ", nrow(comm), " samples, ", ncol(comm), " tips; MPD agrees. Written: ", out)
}

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 1:2) stop("usage: Rscript sample_diversity.R FOLDER [OUT]")
do.call(main, as.list(args))

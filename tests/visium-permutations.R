library(SpatialCellChat)

message("When Visium pairs are filtered, then permutations use the matching unmasked probabilities")
# Given
types <- c("Z", "A", "Y", "B")
spots <- paste0("s", 1:12)
group <- factor(rep(types, each = 3), levels = types)
coords <- data.frame(x = rep(1:4, each = 3) * 100, y = rep(1:3, 4), row.names = spots)
d <- diag(4)[as.integer(group), ]
dimnames(d) <- list(spots, types)
links <- function(i, j, x) {
  Matrix::sparseMatrix(i = i, j = j, x = x, dims = c(12, 12), dimnames = list(spots, spots))
}
pairs <- list(empty = links(integer(), integer(), numeric()),
              distant = links(1, 10, 1),
              mixed = links(c(1, 2, 4, 7, 1), c(1, 2, 4, 10, 7), c(.2, .2, .2, .1, .9)))
chat <- new("SpatialCellChat", idents = group, images = list(coordinates = coords),
            DB = list(interaction = data.frame(row.names = names(pairs))),
            net = list(prob.cell = my_as_sparse3Darray(pairs), tmp = list(prob.cell = pairs)))
dimnames(chat@net$prob.cell) <- list(spots, spots, names(pairs))
set.seed(42)
invisible(future.apply::future_lapply(1:2, identity, future.seed = TRUE))
perms <- replicate(20, sample.int(4))
for (mode in c("sum", "avg")) {
  aggregate.pair <- switch(mode, sum = computeAvgCommunProb_LR_Visium_Sum,
                           avg = computeAvgCommunProb_LR_Visium_Avg)
  null <- sapply(1:20, function(i) {
    boot <- d[, perms[, i]]
    as.vector(aggregate.pair(pairs$mixed, boot, 1 * (boot > 0)))
  })
  for (colo in c(FALSE, if (requireNamespace("raster", quietly = TRUE)) TRUE)) {
    # When
    result <- computeAvgCommunProb_Visium(chat, d, avg.type = mode, nboot = 20,
                                         seed.use = 42, colocalization.use = colo)
    # Then
    observed <- aggregate.pair(pairs$mixed, d, d)
    if (colo) {
      stopifnot(result@net$tmp$LRsig.GGC.counts["distant"] == 0,
                result@net$prob["Z", "Y", "mixed"] == 0,
                result@net$pval["Y", "B", "mixed"] > 0)
      observed[result@images$colocalization > 0.05] <- 0
    }
    expected <- matrix(rowMeans(null > as.vector(observed)), 4, dimnames = dimnames(observed))
    expected[observed == 0] <- 1
    stopifnot(identical(result@net$prob[, , "mixed"], observed),
              identical(result@net$pval[, , "mixed"], expected),
              all(result@net$pval[, , "empty"] == 1))
  }
}

library(SpatialCellChat)

testDistance <- function(scenario, coordinates, interaction.range = 250,
                         contact.range = 10, ratio = 1, tol = 5) {
  message("When ", scenario, ", then distances and contacts match the dense reference")
  # Given
  d <- Rfast::Dist(coordinates)
  selected <- which(d > 0 & d <= (interaction.range + tol) / ratio, arr.ind = TRUE)
  reference <- Matrix::sparseMatrix(i = selected[, 1], j = selected[, 2],
                                    x = d[selected] * ratio)
  contact <- createCellCellContactMatrixFrom_dspatial(reference, contact.range, tol)

  # When
  result <- computeCellDistance(coordinates, interaction.range, contact.range, ratio, tol)

  # Then
  stopifnot(identical(result, list(d.spatial = reference, adj.contact = contact)))
}

testDistance("using default ranges", expand.grid(0:8 * 15, 0:4 * 60))
testDistance("scaling duplicate and isolated points", cbind(c(0, 0, 3, 5, 100), 0),
             interaction.range = 9, contact.range = 5, ratio = 2, tol = 1)
eps <- .Machine$double.eps
boundary <- cbind(c(0, 1 - eps / 2, 1, 1 + eps), 0)
testDistance("at the interaction boundary", boundary, 1, 2, tol = 0)
testDistance("at the contact boundary", boundary, 2, 1, tol = 0)
testDistance("all coordinates coincide", matrix(1, 4, 2))
testDistance("only one point is supplied", matrix(1, 1, 2))
set.seed(42)
testDistance("coordinates are irregular", matrix(rnorm(400), ncol = 2),
             interaction.range = 0.7, contact.range = 0.2, ratio = 1.3, tol = 0.1)
set.seed(413)
tiny <- round(matrix(rnorm(1000), 500), 1) * 1e-160
testDistance("squared distances are subnormal", tiny, Rfast::Dist(tiny)[1, 2], tol = 0)

testDistance("points span adjacent buckets", cbind(c(-512, -257, -256, -1, 0, 255, 256), 0))
testDistance("an interior point is missing", cbind(c(0, NA, 8), 0))

testWorkers <- function() {
  message("When columns are processed concurrently, then both matrices match one worker")
  # Given
  previous <- options(mc.cores = 1L)
  on.exit(options(previous))
  xy <- as.matrix(expand.grid(1:32, 1:32)) * 8
  reference <- computeCellDistance(xy, interaction.range = 40, ratio = 1)

  # When
  options(mc.cores = 2L)
  result <- computeCellDistance(xy, interaction.range = 40, ratio = 1)

  # Then
  stopifnot(identical(result, reference))
}
testWorkers()
testDistance("contact range is missing", cbind(c(0, 1), 0), contact.range = NA)

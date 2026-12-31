make_sites <- function(n = 10) {
  set.seed(1)
  grid <- expand.grid(x = seq_len(n) * 10, y = seq_len(n) * 10)
  grid$a <- grid$x + rnorm(nrow(grid), sd = 5)
  grid$b <- grid$x - grid$y + rnorm(nrow(grid), sd = 5)
  sf::st_as_sf(grid, coords = c("x", "y"), crs = 32720)
}

expect_membership <- function(res, n_rows, number_cluster) {
  expect_named(res$membership, paste0("Cluster_", number_cluster))
  expect_identical(names(res$membership), colnames(res$cluster))
  for (k in number_cluster) {
    name <- paste0("Cluster_", k)
    membership <- res$membership[[name]]
    expect_identical(dim(membership), as.integer(c(n_rows, k)))

    cluster <- res$cluster[, name]
    missing_rows <- is.na(cluster)
    expect_true(all(is.na(membership[missing_rows, ])))

    membership <- membership[!missing_rows, , drop = FALSE]
    expect_true(all(membership >= 0 & membership <= 1))
    expect_equal(rowSums(membership), rep(1, nrow(membership)))
    # The assigned cluster is the one with the highest membership
    expect_identical(
      colnames(membership)[max.col(membership, ties.method = "first")],
      cluster[!missing_rows]
    )
  }
}

test_that("fuzzy_k_means returns the membership of every row", {
  sites <- make_sites()
  sites$a[c(1, 37, 100)] <- NA
  set.seed(1)
  res <- fuzzy_k_means(sites, "a", number_cluster = 2:4)

  expect_membership(res, nrow(sites), 2:4)
  expect_identical(which(is.na(res$membership$Cluster_2[, 1])), c(1L, 37L, 100L))
})

test_that("fuzzy_k_means returns the membership for a single number of clusters", {
  sites <- make_sites()
  set.seed(1)
  res <- fuzzy_k_means(sites, "a", number_cluster = 3)

  expect_membership(res, nrow(sites), 3)
})

test_that("kmspc returns the membership of every row", {
  sites <- make_sites()
  sites$b[c(5, 60)] <- NA
  set.seed(1)
  res <- kmspc(sites, c("a", "b"), number_cluster = 2:3)

  expect_membership(res, nrow(sites), 2:3)
  expect_identical(which(is.na(res$membership$Cluster_3[, 1])), c(5L, 60L))
})

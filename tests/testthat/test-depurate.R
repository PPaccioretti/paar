## tests for depurate
set.seed(3)
crds <- data.frame(
  x = runif(20, min = 232400, max = 232500),
  y = runif(20, min = 6366600, max = 6366700)
)
crds <- crds[order(crds$x, crds$y),]

r <- sample(c(-1, 0, rnorm(17, 2.5), rnorm(1, 4)))
mapa <- data.frame(crds, r)

mapa <- sf::st_as_sf(mapa, coords = c('x', 'y'), crs = 32721)

test_that('concaveman dependency is isntalled', {
  expect_true(require('concaveman'))
})

test_that("edges removes fine", {
  dep <- depurate(x = mapa,
           y = 'r',
           toremove = 'edges',
           buffer = -10)

  expect_equal(sum(is.na(dep$condition)), 4)
  expect_equal(sum(dep$condition == 'border', na.rm = T), 16)
  expect_equal(sum(is.na(dep$condition)) +
                 sum(dep$condition == 'border', na.rm = T), nrow(mapa))
})

test_that("depurate guess y if x has one column", {
  dep <- depurate(x = mapa,
                  toremove = 'edges')

  expect_error({  dep <- depurate(x = cbind(mapa, mapa),
                                    toremove = 'edges')})
})

test_that("depurate checks bbox overlap and CRS when poly_border is provided", {
  make_poly <- function(xmin, xmax, ymin, ymax, crs = 32721) {
    coords <- matrix(
      c(
        xmin, ymin,
        xmax, ymin,
        xmax, ymax,
        xmin, ymax,
        xmin, ymin
      ),
      ncol = 2,
      byrow = TRUE
    )
    sf::st_sf(
      geometry = sf::st_sfc(sf::st_polygon(list(coords)), crs = crs)
    )
  }

  poly_overlap <- make_poly(232400, 232500, 6366600, 6366700)
  dep <- depurate(
    x = mapa,
    y = 'r',
    toremove = 'edges',
    buffer = -10,
    poly_border = poly_overlap
  )
  expect_s3_class(dep, 'paar')
  expect_gt(nrow(dep$depurated_data), 0)

  poly_disjoint <- make_poly(0, 100, 0, 100)
  expect_error(
    depurate(
      x = mapa,
      y = 'r',
      toremove = 'edges',
      buffer = -10,
      poly_border = poly_disjoint
    ),
    "Bounding boxes of 'x' and 'poly_border' do not overlap"
  )
  expect_error(
    depurate(
      x = mapa,
      y = 'r',
      buffer = -10,
      poly_border = poly_disjoint
    ),
    "Bounding boxes of 'x' and 'poly_border' do not overlap"
  )

  poly_diff_crs <- make_poly(232400, 232500, 6366600, 6366700, crs = 32720)
  expect_error(
    depurate(
      x = mapa,
      y = 'r',
      toremove = 'edges',
      buffer = -10,
      poly_border = poly_diff_crs
    ),
    "'x' and 'poly_border' must have the same CRS"
  )

  mapa_na <- sf::st_set_crs(mapa, NA)
  poly_disjoint_na <- make_poly(0, 100, 0, 100, crs = sf::NA_crs_)
  expect_warning(
    expect_error(
      depurate(
        x = mapa_na,
        y = 'r',
        toremove = 'edges',
        buffer = -10,
        poly_border = poly_disjoint_na
      ),
      "Bounding boxes of 'x' and 'poly_border' do not overlap"
    ),
    "crs of object x is NA"
  )

  poly_empty <- sf::st_sf(geometry = sf::st_sfc(sf::st_polygon(), crs = 32721))
  expect_error(
    depurate(
      x = mapa,
      y = 'r',
      toremove = 'edges',
      buffer = -10,
      poly_border = poly_empty
    ),
    "must have non-empty geometries"
  )
})


#
# test_that("remove border", {
#
#
#   paar:::remove_border
# })
# expect_equal(sum(is.na(dep$condition)), 7)
# expect_equal(sum(dep$condition == 'border', na.rm = T), 16)
# expect_equal(sum(is.na(dep$condition)) +
#                sum(dep$condition == 'border', na.rm = T), nrow(mapa))



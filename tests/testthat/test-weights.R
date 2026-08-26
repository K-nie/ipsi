TR <- c("ASI", "PA", "EPP", "EASP", "LD", "LF", "TB")

blups <- function(which = "hs") {
  f <- system.file("extdata", paste0(which, "_blups.csv"), package = "ipsi")
  skip_if_not(nzchar(f) && file.exists(f))
  read.csv(f)
}

test_that("integrated weights sum to one and match the published values", {
  w <- ipsi_weights(blups("hs"), traits = TR, target = "GY")

  expect_equal(sum(w$weight), 1, tolerance = 1e-10)

  ## Table S14, Integrated_Trait_Weight, heat stress
  published <- c(EASP = 0.3234, EPP = 0.1702, LD = 0.1440, LF = 0.1185,
                 TB = 0.1100, PA = 0.0747, ASI = 0.0590)
  got <- stats::setNames(w$weight, w$trait)[names(published)]
  expect_equal(unname(got), unname(published), tolerance = 5e-4)
})

test_that("DS+HS weights match the published values", {
  w <- ipsi_weights(blups("dshs"), traits = TR, target = "GY")

  ## Table S14, Integrated_Trait_Weight, combined drought and heat stress
  published <- c(EASP = 0.3888, EPP = 0.1335, TB = 0.1160, PA = 0.1155,
                 LF = 0.1065, LD = 0.0990, ASI = 0.0405)
  got <- stats::setNames(w$weight, w$trait)[names(published)]
  expect_equal(unname(got), unname(published), tolerance = 5e-4)
})

test_that("Kaiser's rule retains two components in both environments", {
  expect_equal(attr(ipsi_weights(blups("hs"),   TR, "GY"), "n_pc"), 2L)
  expect_equal(attr(ipsi_weights(blups("dshs"), TR, "GY"), "n_pc"), 2L)
})

test_that("n_pc = 'pc1' reproduces the 0.1.0 behaviour", {
  w <- ipsi_weights(blups("hs"), TR, "GY", n_pc = "pc1")

  ## with one component retained the pooled contribution IS the PC1 contribution
  expect_equal(w$pc_contrib, w$pc1_contrib, tolerance = 1e-12)
  expect_equal(w$weight,     w$weight_pc1,  tolerance = 1e-12)
  expect_equal(attr(w, "n_pc"), 1L)

  ## and it differs from the default, which is the point of the change
  w2 <- ipsi_weights(blups("hs"), TR, "GY")
  expect_false(isTRUE(all.equal(w$weight[order(w$trait)],
                                w2$weight[order(w2$trait)])))
})

test_that("weights sum to one for every admissible n_pc", {
  d <- blups("hs")
  for (k in seq_along(TR))
    expect_equal(sum(ipsi_weights(d, TR, "GY", n_pc = k)$weight), 1,
                 tolerance = 1e-10)
})

test_that("n_pc is validated", {
  d <- blups("hs")
  expect_error(ipsi_weights(d, TR, "GY", n_pc = 0),    "between 1")
  expect_error(ipsi_weights(d, TR, "GY", n_pc = 99),   "between 1")
  expect_error(ipsi_weights(d, TR, "GY", n_pc = 2.5),  "whole number")
  expect_error(ipsi_weights(d, TR, "GY", n_pc = "pc2"), "whole number")
})

test_that("direction must be supplied and validated", {
  d <- data.frame(a = rnorm(50), b = rnorm(50), y = rnorm(50))
  expect_error(ipsi(d, traits = c("a", "b"), target = "y",
                    direction = c("h")), "one entry per trait")
  expect_error(ipsi(d, traits = c("a", "b"), target = "y",
                    direction = c("h", "x")), "must be")
})

test_that("scores reverse when direction reverses", {
  set.seed(1)
  d <- data.frame(a = rnorm(60), b = rnorm(60), y = rnorm(60))
  f1 <- ipsi(d, c("a", "b"), "y", direction = c("h", "h"))
  f2 <- ipsi(d, c("a", "b"), "y", direction = c("l", "l"))
  s1 <- f1$scores$IPSI[order(f1$scores$.row)]
  s2 <- f2$scores$IPSI[order(f2$scores$.row)]
  expect_equal(s1, -s2, tolerance = 1e-10)
})

test_that("ipsi() passes n_pc through to the weights", {
  d <- blups("hs")
  dir <- stats::setNames(c("l", "l", "h", "l", "l", "l", "l"), TR)
  f1 <- ipsi(d, TR, "GY", direction = dir)
  f2 <- ipsi(d, TR, "GY", direction = dir, n_pc = "pc1")
  expect_equal(attr(f1$weights, "n_pc"), 2L)
  expect_equal(attr(f2$weights, "n_pc"), 1L)
})

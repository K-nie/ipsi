test_that("integrated weights sum to one and match the published values", {
  skip_if_not(file.exists(system.file("extdata", "hs_blups.csv", package = "ipsi")))
  d <- read.csv(system.file("extdata", "hs_blups.csv", package = "ipsi"))
  tr <- c("ASI", "PA", "EPP", "EASP", "LD", "LF", "TB")
  w  <- ipsi_weights(d, traits = tr, target = "GY")

  expect_equal(sum(w$weight), 1, tolerance = 1e-8)

  published <- c(EASP = 0.323, LD = 0.166, EPP = 0.158, PA = 0.109,
                 LF = 0.094, ASI = 0.077, TB = 0.074)
  got <- setNames(w$weight, w$trait)[names(published)]
  expect_equal(unname(got), unname(published), tolerance = 0.002)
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

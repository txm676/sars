context("rssoptim")

test_that("a converged fit is kept when the Hessian is not finite", {
  skip_on_cran()
  data(aegean)
  set.seed(1)
  fit <- suppressWarnings(sar_chapman(aegean, verb = FALSE))
  #a start (on the package's own partial grid scale) from which optim
  #converges to RSS 426.9, but the finite-difference Hessian at the
  #solution is not finite; this start used to be counted as a failed fit
  start <- c(seq(0.1, 500, length.out = 100)[7], 259, 18)
  names(start) <- fit$model$parNames
  res <- rssoptim(fit$model, fit$data, start = start, verb = FALSE)
  expect_equal(res$value, 426.9138, tolerance = 1e-4)
  expect_true(res$verge)
})


test_that("models that used to stop on a flat line now fit", {
  skip_on_cran()
  #ant data from test_warnings.R: epm2 used to return the flat-line fit
  #(RSS 19543) because every better start was discarded
  ant <- data.frame("A" = c(3.210e-06, 3.740e-06, 4.050e-06, 4.210e-06,
                            4.990e-06, 5.270e-06, 5.560e-06, 5.770e-06,
                            6.910e-06, 7.970e-06, 8.000e-06, 8.560e-06,
                            3.013e-05, 3.921e-05, 4.616e-05, 6.053e-05,
                            9.337e-05),
                    "S" = c(0, 13, 13, 14, 16, 16, 17, 16, 14, 20, 20, 23,
                            38, 47, 58, 59, 77))
  set.seed(1)
  expect_lt(sar_epm2(ant, verb = FALSE)$value, 1000)
  #chapman with only its default start used to fail on aegean
  data(aegean)
  expect_equal(sar_chapman(aegean, grid_start = "none")$value, 426.9138,
               tolerance = 1e-4)
})

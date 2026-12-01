
# Create a deterministic multiply imputed adjustedsurv object
# with known point estimates and bootstrap standard errors.
make_mi_curve_test_fixture <- function(estimates, within_ses,
                                       groups=c("A", "B")) {

  make_curve <- function(estimate) {

    times <- 0:10

    curves <- lapply(seq_along(groups), function(j) {

      surv <- if (j == 1) {
        c(1, rep(0.8, 10))
      } else if (j == 2) {
        c(1, rep(0.8 - estimate / 9, 10))
      } else {
        c(1, rep(0.4, 10))
      }

      data.frame(
        time=times,
        surv=surv,
        group=factor(rep(groups[j], length(times)), levels=groups)
      )
    })

    out <- do.call(rbind, curves)
    rownames(out) <- NULL
    out
  }

  imputations <- lapply(seq_along(estimates), function(i) {

    # Three bootstrap estimates with the specified sample SD
    boot_estimates <- estimates[i] +
      within_ses[i] * c(-1, 0, 1)

    boot_data <- do.call(rbind, lapply(seq_along(boot_estimates),
                                       function(b) {
                                         dat <- make_curve(boot_estimates[b])
                                         dat$boot <- b
                                         dat
                                       }))

    adj_i <- list(
      adj=make_curve(estimates[i]),
      boot_data=boot_data,
      categorical=length(groups) > 2,
      method="km"
    )

    class(adj_i) <- "adjustedsurv"

    adj_i
  })

  out <- list(
    mids_analyses=imputations,
    adj=imputations[[1]]$adj,
    categorical=length(groups) > 2,
    method="km"
  )

  class(out) <- "adjustedsurv"

  return(out)
}

test_that("adjusted_curve_test pools MI standard errors correctly", {

  estimates <- c(0.10, 0.20, 0.35)
  within_ses <- c(0.02, 0.04, 0.06)

  adj <- make_mi_curve_test_fixture(
    estimates=estimates,
    within_ses=within_ses
  )

  # Pooled result
  pooled <- adjusted_curve_test(adj, to=10)

  # Results from individual imputations
  single <- lapply(adj$mids_analyses,
                   adjusted_curve_test,
                   to=10)

  imp_est <- vapply(single, function(x) {
    x$observed_diff_integral
  }, numeric(1))

  imp_se <- vapply(single, function(x) {
    x$integral_se
  }, numeric(1))

  # Verify that the fixture produces the intended values
  expect_equal(imp_est, estimates)
  expect_equal(imp_se, within_ses)

  # Independently calculate Rubin's pooled SE
  expected_se <- sqrt(
    mean(imp_se^2) +
      (1 + 1/length(imp_est)) * stats::var(imp_est)
  )

  expect_equal(pooled$observed_diff_integral, mean(estimates))
  expect_equal(pooled$integral_se, expected_se)

  # The between-imputation variance must increase the SE
  expect_gt(pooled$integral_se, mean(within_ses))
})

test_that("adjusted_curve_test pools MI standard errors in pairwise comparisons", {

  estimates <- c(0.10, 0.20, 0.35)
  within_ses <- c(0.02, 0.04, 0.06)

  # Three treatment groups activate the categorical branch
  adj <- make_mi_curve_test_fixture(
    estimates=estimates,
    within_ses=within_ses,
    groups=c("A", "B", "C")
  )

  pooled <- adjusted_curve_test(adj, to=10)

  single <- lapply(adj$mids_analyses,
                   adjusted_curve_test,
                   to=10)

  # Extract the A vs. B comparison
  imp_est <- vapply(single, function(x) {
    x[["A vs. B"]]$observed_diff_integral
  }, numeric(1))

  imp_se <- vapply(single, function(x) {
    x[["A vs. B"]]$integral_se
  }, numeric(1))

  expect_equal(imp_est, estimates)
  expect_equal(imp_se, within_ses)

  expected_se <- sqrt(
    mean(imp_se^2) +
      (1 + 1/length(imp_est)) * stats::var(imp_est)
  )

  expect_equal(
    pooled[["A vs. B"]]$integral_se,
    expected_se
  )
})

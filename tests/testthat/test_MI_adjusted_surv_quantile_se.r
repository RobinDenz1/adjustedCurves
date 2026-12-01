
# Create a deterministic MI adjustedsurv object with known quantile
# estimates and within-imputation bootstrap standard errors.
make_mi_surv_quantile_fixture <- function(q_estimates, within_ses,
                                          groups=c("A", "B")) {

  make_curve <- function(q_values) {

    curves <- lapply(seq_along(groups), function(j) {

      q <- q_values[j]

      data.frame(
        time=c(0, q - 1, q, q + 1),
        surv=c(1, 0.8, 0.4, 0.2),
        group=factor(rep(groups[j], 4), levels=groups)
      )
    })

    out <- do.call(rbind, curves)
    rownames(out) <- NULL

    return(out)
  }

  imputations <- lapply(seq_len(nrow(q_estimates)), function(i) {

    # Three bootstrap replicates with the desired standard deviation
    boot_data <- do.call(rbind, lapply(seq_len(3), function(b) {

      q_boot <- q_estimates[i, ] +
        within_ses[i, ] * c(-1, 0, 1)[b]

      dat <- make_curve(q_boot)
      dat$boot <- b

      return(dat)
    }))

    imp <- list(
      adj=make_curve(q_estimates[i, ]),
      boot_data=boot_data,
      method="km",
      conf_level=0.95,
      categorical=FALSE
    )

    class(imp) <- "adjustedsurv"

    return(imp)
  })

  out <- list(
    mids_analyses=imputations,
    adj=make_curve(colMeans(q_estimates)),
    method="km",
    conf_level=0.95,
    categorical=FALSE
  )

  class(out) <- "adjustedsurv"

  return(out)
}


test_that("adjusted_surv_quantile pools MI bootstrap SEs using Rubin's rules", {

  # Rows represent imputations; columns represent treatment groups
  q_estimates <- rbind(
    c(A=3.0, B=4.0),
    c(A=3.2, B=4.1),
    c(A=3.6, B=4.4)
  )

  within_ses <- rbind(
    c(A=0.10, B=0.15),
    c(A=0.20, B=0.20),
    c(A=0.30, B=0.25)
  )

  adj <- make_mi_surv_quantile_fixture(
    q_estimates=q_estimates,
    within_ses=within_ses
  )

  pooled <- adjusted_surv_quantile(
    adj,
    p=0.5,
    conf_int=TRUE,
    contrast="diff"
  )

  # Rubin's rules applied separately to each treatment group
  rubin_se <- function(est, se) {
    m <- length(est)
    sqrt(mean(se^2) + (1 + 1/m) * stats::var(est))
  }

  se_a <- rubin_se(q_estimates[, "A"], within_ses[, "A"])
  se_b <- rubin_se(q_estimates[, "B"], within_ses[, "B"])

  # The current contrast implementation combines the two group SEs
  expected_se <- sqrt(se_a^2 + se_b^2)

  expect_equal(pooled$se, expected_se)
})

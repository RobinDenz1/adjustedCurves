
paired_boot_integrals <- function(adj, from, to,
                                  interpolation="steps") {

  boot_ids <- sort(unique(adj$boot_data$boot))

  out <- lapply(boot_ids, function(i) {

    dat <- adj$boot_data[adj$boot_data$boot == i, , drop=FALSE]

    fake <- list(adj=dat)
    class(fake) <- class(adj)[1]

    auc <- area_under_curve(
      adj=fake,
      from=from,
      to=to,
      conf_int=FALSE,
      conf_level=0.95,
      interpolation=interpolation
    )

    data.frame(
      boot=i,
      to=auc$to,
      group=as.character(auc$group),
      auc=auc$auc
    )
  })

  return(dplyr::bind_rows(out))
}

library(survival)

set.seed(3)

dat <- sim_confounded_surv(n=100, max_t=1.5)
dat$group <- factor(dat$group)

mod <- survival::coxph(
  survival::Surv(time, event) ~ group + x1 + x2,
  data=dat,
  x=TRUE
)

adj_direct <- adjustedsurv(
  data=dat,
  variable="group",
  ev_time="time",
  event="event",
  method="direct",
  outcome_model=mod,
  times=seq(0, 1.5, by=0.05),
  bootstrap=TRUE,
  n_boot=20
)

test_that("adjusted_rmst uses paired bootstrap integrals", {

  boots <- paired_boot_integrals(adj_direct, from=0, to=1)

  auc_1 <- boots$auc[boots$group == "0"]
  auc_2 <- boots$auc[boots$group == "1"]

  ok <- !is.na(auc_1) & !is.na(auc_2)
  auc_1 <- auc_1[ok]
  auc_2 <- auc_2[ok]

  paired <- adjusted_rmst(
    adj_direct, to=1, conf_int=TRUE, contrast="diff"
  )

  unpaired <- adjusted_rmst(
    adj_direct, to=1, conf_int=TRUE, contrast="diff",
    paired_boot=FALSE
  )

  expect_equal(paired$se, stats::sd(auc_1 - auc_2))
  expect_equal(paired$diff, unpaired$diff)

  # The explicitly unpaired calculation retains the old behavior
  individual <- adjusted_rmst(adj_direct, to=1, conf_int=TRUE)

  expect_equal(
    unpaired$se,
    sqrt(sum(individual$se^2))
  )

  # Also check that the ratio uses the paired covariance in Fieller's method
  ratio <- adjusted_rmst(
    adj_direct, to=1, conf_int=TRUE, contrast="ratio"
  )

  point <- adjusted_rmst(adj_direct, to=1)

  expected <- fieller_ratio_ci(
    a=point$rmst[1],
    b=point$rmst[2],
    a_se=stats::sd(auc_1),
    b_se=stats::sd(auc_2),
    ab_cov=stats::cov(auc_1, auc_2),
    conf_level=0.95
  )

  expect_equal(ratio$ci_lower, expected$ci_lower)
  expect_equal(ratio$ci_upper, expected$ci_upper)
})

test_that("adjusted_rmtl uses paired bootstrap integrals for survival data", {

  boots <- paired_boot_integrals(adj_direct, from=0, to=1)

  auc_1 <- boots$auc[boots$group == "0"]
  auc_2 <- boots$auc[boots$group == "1"]

  ok <- !is.na(auc_1) & !is.na(auc_2)

  paired <- adjusted_rmtl(
    adj_direct, to=1, conf_int=TRUE, contrast="diff"
  )

  expect_equal(
    paired$se,
    stats::sd((1 - auc_1[ok]) - (1 - auc_2[ok]))
  )
})


set.seed(44)

dat_crisk <- sim_confounded_crisk(n=100, max_t=1.5)
dat_crisk$group <- factor(dat_crisk$group)

adj_cif <- adjustedcif(
  data=dat_crisk,
  variable="group",
  ev_time="time",
  event="event",
  method="aalen_johansen",
  cause=1,
  bootstrap=TRUE,
  n_boot=20
)

test_that("adjusted_rmtl uses paired bootstrap integrals for CIF data", {

  boots <- paired_boot_integrals(adj_cif, from=0, to=1)

  auc_1 <- boots$auc[boots$group == "0"]
  auc_2 <- boots$auc[boots$group == "1"]

  ok <- !is.na(auc_1) & !is.na(auc_2)

  paired <- adjusted_rmtl(
    adj_cif, to=1, conf_int=TRUE, contrast="diff"
  )

  expect_equal(paired$se, stats::sd(auc_1[ok] - auc_2[ok]))
})

test_that("paired_boot must be logical", {
  expect_error(
    adjusted_rmst(adj_direct, to=1, paired_boot=NA),
    "'paired_boot' must be either TRUE or FALSE"
  )

  expect_error(
    adjusted_rmtl(adj_direct, to=1, paired_boot=1),
    "'paired_boot' must be either TRUE or FALSE"
  )
})

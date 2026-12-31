
set.seed(42)

sim_dat <- readRDS(system.file("testdata",
                               "d_sim_crisk_n_50.Rds",
                               package="adjustedCurves"))
sim_dat$group <- as.factor(sim_dat$group)

# estimate propensity score
mod <- glm(group ~ x1 + x2 + x3 + x4 + x5 + x6, data=sim_dat,
           family="binomial")
ps_score <- mod$fitted.values

test_that("2 treatments, no conf_int, no boot", {
  adj <- adjustedcif(data=sim_dat,
                     variable="group",
                     ev_time="time",
                     event="event",
                     method="matching",
                     conf_int=FALSE,
                     treatment_model=mod,
                     cause=1)
  expect_s3_class(adj, "adjustedcif")
  expect_true(is.numeric(adj$adj$cif))
})

test_that("2 treatments, no conf_int, no boot, with ps_score", {
  adj <- adjustedcif(data=sim_dat,
                     variable="group",
                     ev_time="time",
                     event="event",
                     method="matching",
                     conf_int=FALSE,
                     bootstrap=FALSE,
                     n_boot=2,
                     treatment_model=ps_score,
                     cause=1)
  expect_s3_class(adj, "adjustedcif")
  expect_true(is.numeric(adj$adj$cif))
})

test_that("weights are used when there are ties in the propensity score", {
  # one binary confounder, so that only two distinct propensity scores exist
  set.seed(1234)
  n <- 300
  x <- rbinom(n, size=1, prob=0.5)
  group <- rbinom(n, size=1, prob=ifelse(x==1, 0.9, 0.5))
  dat <- data.frame(x=x, group=factor(group),
                    time=ceiling(rexp(n, rate=0.05 + 0.15*x)),
                    event=sample(0:2, size=n, replace=TRUE,
                                 prob=c(0.2, 0.5, 0.3)))
  mod <- glm(group ~ x, data=dat, family="binomial")
  times <- c(0, 2, 5, 10)

  # matching everyone to all individuals with the same x in the other group is
  # equal to weighting by n_x / n_x_group, using the Aalen-Johansen estimator
  weights <- ave(rep(1, n), x, FUN=sum) / ave(rep(1, n), x, group, FUN=sum)

  for (cause in c(1, 2)) {
    adj <- adjustedcif(data=dat, variable="group", ev_time="time",
                       event="event", method="matching", treatment_model=mod,
                       cause=cause, times=times)$adj

    for (lev in c(0, 1)) {
      w <- weights[group==lev]
      dat_g <- dat[group==lev, ]
      tj <- sort(unique(dat_g$time))
      at_risk <- vapply(tj, function(t) sum(w[dat_g$time >= t]), numeric(1))
      d_1 <- vapply(tj, function(t) sum(w[dat_g$time==t & dat_g$event==cause]),
                    numeric(1))
      d_all <- vapply(tj, function(t) sum(w[dat_g$time==t & dat_g$event!=0]),
                      numeric(1))
      surv_before <- c(1, cumprod(1 - d_all/at_risk)[-length(tj)])
      cif <- cumsum(surv_before * d_1/at_risk)
      expected <- vapply(times, function(t) sum(diff(c(0, cif))[tj <= t]),
                         numeric(1))

      expect_equal(adj$cif[adj$group==lev], expected)
    }
  }
})

test_that("same results as adjustedsurv() without competing events", {
  dat <- sim_dat
  dat$event <- as.numeric(dat$event==1)
  dat$x1 <- as.numeric(dat$x1 > 0)
  mod <- glm(group ~ x1, data=dat, family="binomial")
  times <- c(0, 0.2, 0.4, 0.6)

  surv <- adjustedsurv(data=dat, variable="group", ev_time="time",
                       event="event", method="matching",
                       treatment_model=mod, times=times)$adj
  cif <- suppressWarnings(adjustedcif(data=dat, variable="group",
                                      ev_time="time", event="event",
                                      method="matching", treatment_model=mod,
                                      cause=1, times=times)$adj)
  expect_equal(cif$cif, 1 - surv$surv)
})

test_that("bootstrap samples without events of interest are used", {
  dat <- sim_dat
  dat$x1 <- as.numeric(dat$x1 > 0)
  # only a single event of interest, which many bootstrap samples do not have
  dat$event[which(dat$event==1)[-1]] <- 0
  mod <- glm(group ~ x1, data=dat, family="binomial")

  set.seed(42)
  adj <- suppressWarnings(adjustedcif(data=dat, variable="group",
                                      ev_time="time", event="event",
                                      method="matching", treatment_model=mod,
                                      cause=1, bootstrap=TRUE, n_boot=10,
                                      times=0.1))
  expect_true(!anyNA(adj$boot_data$cif))
  expect_true(all(adj$boot_adj$n_boot==10))
})

test_that("error when there are no events of the specified cause", {
  mod <- glm(group ~ x1, data=sim_dat, family="binomial")
  expect_error(adjustedcif(data=sim_dat, variable="group", ev_time="time",
                           event="event", method="matching",
                           treatment_model=mod, cause=3),
               "There are no events of the specified 'cause' in 'data'.")
})

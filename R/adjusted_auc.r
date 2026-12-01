
## calculate area under curve of adjustedsurv, adjustedcif objects
area_under_curve <- function(adj, from, to, conf_int, conf_level,
                             interpolation) {

  # silence checks
  . <- se <- group <- var_w <- var_b <- n_boot <- NULL

  levs <- levels(adj$adj$group)
  mode <- ifelse(inherits(adj, "adjustedsurv"), "surv", "cif")

  ## Using multiple imputation
  if (!is.null(adj$mids_analyses)) {

    # perform analysis on each MI object
    mids_out <- vector(mode="list", length=length(adj$mids_analyses))
    for (i in seq_len(length(adj$mids_analyses))) {

      mids_out[[i]] <- area_under_curve(adj$mids_analyses[[i]],
                                        to=to, from=from, conf_int=conf_int,
                                        conf_level=conf_level,
                                        interpolation=interpolation)
    }
    mids_out <- dplyr::bind_rows(mids_out)

    # pool results
    if (!conf_int) {
      out <- mids_out %>%
        dplyr::group_by(., to, group) %>%
        dplyr::summarise(auc=mean(auc))
      out <- as.data.frame(out)
    } else {
      # use Rubins Rule, as in adjustedsurv() and adjustedcif()
      out <- mids_out %>%
        dplyr::group_by(., to, group) %>%
        dplyr::summarise(var_w=mean(se^2),
                         var_b=stats::var(auc),
                         auc=mean(auc),
                         se=sqrt(var_w + var_b + var_b/dplyr::n()),
                         n_boot=min(n_boot))

      auc_ci <- confint_surv(surv=out$auc,
                             se=out$se,
                             conf_level=conf_level,
                             conf_type="plain")
      out <- data.frame(to=out$to,
                        group=factor(out$group, levels=levs),
                        auc=out$auc,
                        se=out$se,
                        ci_lower=auc_ci$left,
                        ci_upper=auc_ci$right,
                        n_boot=out$n_boot)
    }

    return(out)

  ## single analysis
  } else {

    if (conf_int & !is.null(adj$boot_adj)) {

      n_boot <- max(adj$boot_data$boot)
      booted_aucs <- vector(mode="list", length=n_boot)

      for (i in seq_len(n_boot)) {

        # select one bootstrap data set each
        boot_dat <- adj$boot_data[adj$boot_data$boot==i, ]

        # create fake adjustedsurv object
        fake_object <- list(adj=boot_dat)
        if (mode=="surv") {
          class(fake_object) <- "adjustedsurv"
        } else {
          class(fake_object) <- "adjustedcif"
        }

        # recursion call
        adj_auc <- area_under_curve(fake_object, from=from, to=to,
                                    conf_int=FALSE,
                                    interpolation=interpolation)
        adj_auc$boot <- i
        booted_aucs[[i]] <- adj_auc
      }
      booted_aucs <- as.data.frame(dplyr::bind_rows(booted_aucs))
    }

    ## core of the function
    out <- vector(mode="list", length=length(levs))
    for (i in seq_len(length(levs))) {

      surv_dat <- adj$adj[adj$adj$group==levs[i], ]
      surv_dat$group <- NULL
      surv_dat$se <- NULL
      surv_dat$ci_lower <- NULL
      surv_dat$ci_upper <- NULL
      surv_dat$boot <- NULL

      auc <- exact_integral(data=surv_dat, from=from, to=to, est=mode,
                            interpolation=interpolation)
      out[[i]] <- data.frame(to=to, group=levs[i], auc=auc)
    }
    out <- dplyr::bind_rows(out)
    out$group <- factor(out$group, levels=levs)
    out <- out[order(out$to, out$group),]

    if (conf_int & !is.null(adj$boot_adj)) {

      out_boot <- booted_aucs %>%
        dplyr::group_by(., to, group) %>%
        dplyr::summarise(se=stats::sd(auc, na.rm=TRUE),
                         n_boot=sum(!is.na(auc)))
      out_boot$group <- NULL

      auc_ci <- confint_surv(surv=out$auc,
                             se=out_boot$se,
                             conf_level=conf_level,
                             conf_type="plain")
      out <- data.frame(to=out$to,
                        group=factor(out$group, levels=levs),
                        auc=out$auc,
                        se=out_boot$se,
                        ci_lower=auc_ci$left,
                        ci_upper=auc_ci$right,
                        n_boot=out_boot$n_boot)

    }
    return(out)
  }
}

## Estimate the covariance between paired bootstrap integrals
paired_boot_auc_cov <- function(adj, group_1, group_2, from, to,
                                interpolation) {

  levs <- levels(adj$adj$group)

  if (is.null(group_1) | is.null(group_2)) {
    group_1 <- levs[1]
    group_2 <- levs[2]
  }

  to <- sort(unique(to))

  if (inherits(adj, "adjustedsurv")) {
    est_type <- "surv"
  } else {
    est_type <- "cif"
  }

  # Calculate variances and covariance using complete pairs only
  cov_pairs <- function(x, y) {

    ok <- !is.na(x) & !is.na(y)

    if (sum(ok) < 2L) {
      return(rep(NA_real_, 3))
    }

    out <- c(var_0=stats::var(x[ok]),
             var_1=stats::var(y[ok]),
             cov_01=stats::cov(x[ok], y[ok]))
    return(out)
  }

  # Calculate the integral for each group in one bootstrap sample
  get_integrals <- function(dat) {

    get_one_group <- function(group) {

      group_dat <- dat[dat$group == group, , drop=FALSE]

      if (nrow(group_dat) == 0) {
        return(rep(NA_real_, length(to)))
      }

      group_dat <- group_dat[order(group_dat$time), , drop=FALSE]

      out <- vapply(to, function(t) {
        exact_integral(
          data=group_dat,
          from=from,
          to=t,
          est=est_type,
          interpolation=interpolation
        )
      }, numeric(1))

      return(out)
    }

    out <- list(
      auc_1=get_one_group(group_1),
      auc_2=get_one_group(group_2)
    )
    return(out)
  }

  ## Multiple imputation
  if (!is.null(adj$mids_analyses)) {

    m <- length(adj$mids_analyses)

    # Within-imputation covariance matrices
    imp_cov <- lapply(
      adj$mids_analyses,
      paired_boot_auc_cov,
      group_1=group_1,
      group_2=group_2,
      from=from,
      to=to,
      interpolation=interpolation
    )

    # Point estimates in each imputation
    imp_auc <- lapply(adj$mids_analyses, function(x) {
      area_under_curve(
        adj=x,
        from=from,
        to=to,
        conf_int=FALSE,
        conf_level=0.95,
        interpolation=interpolation
      )
    })

    out <- lapply(seq_along(to), function(j) {

      # Average within-imputation covariance
      within_mat <- do.call(cbind, lapply(imp_cov, function(x) {
        unlist(
          x[j, c("var_0", "var_1", "cov_01")],
          use.names=FALSE
        )
      }))

      within_cov <- rowMeans(within_mat, na.rm=TRUE)

      # Between-imputation covariance of the point estimates
      if (m > 1L) {

        est_1 <- vapply(imp_auc, function(x) {
          x$auc[x$to == to[j] &
                  as.character(x$group) == group_1]
        }, numeric(1))

        est_2 <- vapply(imp_auc, function(x) {
          x$auc[x$to == to[j] &
                  as.character(x$group) == group_2]
        }, numeric(1))

        between_cov <- cov_pairs(est_1, est_2)

      } else {
        between_cov <- c(0, 0, 0)
      }

      # Rubin's rules
      total_cov <- within_cov + (1 + 1/m) * between_cov

      data.frame(
        to=to[j],
        var_0=total_cov[1],
        var_1=total_cov[2],
        cov_01=total_cov[3]
      )
    })

    return(dplyr::bind_rows(out))
  }

  # single dataset
  boot_ids <- sort(unique(adj$boot_data$boot))

  boot_ests <- lapply(boot_ids, function(i) {
    dat <- adj$boot_data[adj$boot_data$boot == i, , drop=FALSE]
    get_integrals(dat)
  })

  auc_1 <- do.call(rbind, lapply(boot_ests, function(x) x$auc_1))
  auc_2 <- do.call(rbind, lapply(boot_ests, function(x) x$auc_2))

  covs <- t(vapply(seq_along(to), function(j) {
    cov_pairs(auc_1[, j], auc_2[, j])
  }, numeric(3)))

  out <- data.frame(to=to, var_0=covs[, 1], var_1=covs[, 2],
                    cov_01=covs[, 3])
  return(out)
}

## get difference of AUC values + confidence intervals and p_value
auc_difference <- function(data, group_1, group_2, conf_int,
                           conf_level, boot_cov=NULL) {

  if (is.null(group_1) | is.null(group_2)) {
    group_1 <- levels(data$group)[1]
    group_2 <- levels(data$group)[2]
  }

  dat_1 <- data[data$group == group_1, ]
  dat_2 <- data[data$group == group_2, ]

  out <- data.frame(to=dat_1$to, diff=dat_1$auc - dat_2$auc)

  if (conf_int) {

    if (is.null(boot_cov)) {

      out$se <- sqrt(dat_1$se^2 + dat_2$se^2)

    } else {

      boot_cov <- boot_cov[match(dat_1$to, boot_cov$to), ]

      out$se <- sqrt(
        boot_cov$var_0 + boot_cov$var_1 - 2*boot_cov$cov_01
      )
    }

    diff_ci <- confint_surv(
      surv=out$diff,
      se=out$se,
      conf_level=conf_level,
      conf_type="plain"
    )

    out$ci_lower <- diff_ci$left
    out$ci_upper <- diff_ci$right

    t_stat <- out$diff / out$se
    out$p_value <- 2 * stats::pnorm(abs(t_stat), lower.tail=FALSE)
  }

  return(out)
}

## get ratio of AUC values + confidence intervals and p_value
auc_ratio <- function(data, group_1, group_2, conf_int,
                      conf_level, boot_cov=NULL) {

  if (is.null(group_1) | is.null(group_2)) {
    group_1 <- levels(data$group)[1]
    group_2 <- levels(data$group)[2]
  }

  dat_1 <- data[data$group == group_1, ]
  dat_2 <- data[data$group == group_2, ]

  if (conf_int) {

    if (is.null(boot_cov)) {

      a_se <- dat_1$se
      b_se <- dat_2$se
      ab_cov <- 0

    } else {

      boot_cov <- boot_cov[match(dat_1$to, boot_cov$to), ]

      a_se <- sqrt(boot_cov$var_0)
      b_se <- sqrt(boot_cov$var_1)
      ab_cov <- boot_cov$cov_01
    }

    ratio_ci <- fieller_ratio_ci(
      a=dat_1$auc,
      b=dat_2$auc,
      a_se=a_se,
      b_se=b_se,
      conf_level=conf_level,
      ab_cov=ab_cov
    )

    out <- data.frame(
      to=dat_1$to,
      ratio=ratio_ci$ratio,
      ci_lower=ratio_ci$ci_lower,
      ci_upper=ratio_ci$ci_upper
    )

    out$p_value <- fieller_p_val(
      a=dat_1$auc,
      b=dat_2$auc,
      a_se=a_se,
      b_se=b_se,
      ab_cov=ab_cov
    )

  } else {
    out <- data.frame(to=dat_1$to, ratio=dat_1$auc / dat_2$auc)
  }

  return(out)
}

## function to calculate the restricted mean survival time of each
## adjusted survival curve previously estimated using the adjustedsurv function
#' @export
adjusted_rmst <- function(adjsurv, to, from=0, conf_int=FALSE,
                          conf_level=0.95, interpolation="steps",
                          contrast="none", group_1=NULL, group_2=NULL,
                          paired_boot=TRUE) {

  check_inputs_adj_rmst(adjsurv=adjsurv, from=from, to=to, conf_int=conf_int,
                        contrast=contrast, paired_boot=paired_boot)

  # set to FALSE if it can't be done
  if (conf_int & is.null(adjsurv$boot_adj)) {
    conf_int <- FALSE
  }

  out <- area_under_curve(adj=adjsurv, to=to, from=from,
                          conf_int=conf_int, conf_level=conf_level,
                          interpolation=interpolation)

  # get paired bootstrap covariance if needed
  if (conf_int && paired_boot && contrast %in% c("diff", "ratio")) {
    boot_cov <- paired_boot_auc_cov(
      adj=adjsurv,
      group_1=group_1,
      group_2=group_2,
      from=from,
      to=to,
      interpolation=interpolation
    )
  } else {
    boot_cov <- NULL
  }

  if (contrast=="diff") {
    out <- auc_difference(data=out, group_1=group_1, group_2=group_2,
                          conf_int=conf_int, conf_level=conf_level,
                          boot_cov=boot_cov)
  } else if (contrast=="ratio") {
    out <- auc_ratio(data=out, group_1=group_1, group_2=group_2,
                     conf_int=conf_int, conf_level=conf_level,
                     boot_cov=boot_cov)
  } else if (conf_int) {
    colnames(out) <- c("to", "group", "rmst", "se", "ci_lower", "ci_upper",
                       "n_boot")
  } else {
    colnames(out) <- c("to", "group", "rmst")
  }

  return(out)
}

## function to calculate the restricted mean time lost of each
## adjusted CIF previously estimated using the adjustedsurv/adjustedcif function
#' @export
adjusted_rmtl <- function(adj, to, from=0, conf_int=FALSE,
                          conf_level=0.95, interpolation="steps",
                          contrast="none", group_1=NULL, group_2=NULL,
                          paired_boot=TRUE) {

  check_inputs_adj_rmtl(adj=adj, from=from, to=to, conf_int=conf_int,
                        contrast=contrast, paired_boot=paired_boot)

  # set to FALSE if it can't be done
  if (conf_int & is.null(adj$boot_adj)) {
    conf_int <- FALSE
  }

  # calculate area under curve
  out <- area_under_curve(adj=adj, to=to, from=from, conf_int=conf_int,
                          conf_level=conf_level,
                          interpolation=interpolation)

  # get paired bootstrap covariance if needed
  if (conf_int && paired_boot && contrast %in% c("diff", "ratio")) {
    boot_cov <- paired_boot_auc_cov(
      adj=adj,
      group_1=group_1,
      group_2=group_2,
      from=from,
      to=to,
      interpolation=interpolation
    )
  } else {
    boot_cov <- NULL
  }

  # take area above curve instead
  if (inherits(adj, "adjustedsurv")) {

    full_area <- (to - from) * 1
    out$auc <- rep(full_area, each=length(unique(out$group))) - out$auc

    # recalculate bootstrap CI
    if (conf_int) {
      auc_ci <- confint_surv(surv=out$auc,
                             se=out$se,
                             conf_level=conf_level,
                             conf_type="plain")
      out$ci_lower <- auc_ci$left
      out$ci_upper <- auc_ci$right
    }
  }

  if (contrast=="diff") {
    out <- auc_difference(data=out, group_1=group_1, group_2=group_2,
                          conf_int=conf_int, conf_level=conf_level,
                          boot_cov=boot_cov)
  } else if (contrast=="ratio") {
    out <- auc_ratio(data=out, group_1=group_1, group_2=group_2,
                     conf_int=conf_int, conf_level=conf_level,
                     boot_cov=boot_cov)
  } else if (conf_int) {
    colnames(out) <- c("to", "group", "rmtl", "se", "ci_lower",
                       "ci_upper", "n_boot")
  } else {
    colnames(out) <- c("to", "group", "rmtl")
  }

  return(out)
}

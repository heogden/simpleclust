#'@export
fit_mod_gamm <- function(data, nbasis = 10, z_fun,
                         re_structure = c("correlated", "independent"),
                         method = "REML",
                         n_re_max = 10,
                         ...) {

  add_meta <- function(fit, z_fun_used, z_names, nbasis, re_structure, dat, truncated) {
    fit$z_fun <- z_fun_used
    fit$z_names <- z_names
    fit$nbasis <- nbasis
    fit$re_structure <- re_structure
    fit$group_var <- "c"
    fit$data_used <- dat
    fit$truncated <- truncated
    fit
  }

  re_structure <- match.arg(re_structure)

  req <- c("c", "x", "y")
  miss <- setdiff(req, names(data))
  if (length(miss) > 0) {
    stop("data must contain columns: ", paste(req, collapse = ", "),
         ". Missing: ", paste(miss, collapse = ", "))
  }

  dat <- data
  dat$c <- as.factor(dat$c)

  n_obs_per_cluster_min <- min(table(data$c))
  n_re_max_new <- min(n_obs_per_cluster_min, n_re_max)

  Z <- z_fun(dat$x)
  if (is.vector(Z)) Z <- matrix(Z, ncol = 1)
  Z <- as.matrix(Z)

  truncated <- FALSE
  z_fun_used <- z_fun
  if (ncol(Z) > n_re_max_new) {
    Z <- Z[, 1:n_re_max_new, drop = FALSE]
    z_fun_used <- function(x) z_fun(x)[, 1:n_re_max_new, drop = FALSE]
    truncated <- TRUE
    warning("Truncating the number of random effects to ", n_re_max_new)
  }

  if (nrow(Z) != nrow(dat)) stop("z_fun(data$x) must return one row per row of data.")
  if (ncol(Z) < 1) stop("z_fun(data$x) must return at least one column.")
  if (!is.numeric(Z)) stop("z_fun(data$x) must return a numeric vector or matrix.")
  if (any(!is.finite(Z))) stop("z_fun(data$x) returned non-finite values.")

  z_names <- paste0("z", seq_len(ncol(Z)))
  colnames(Z) <- z_names
  dat[z_names] <- Z

  rand_form <- stats::as.formula(
    paste("~", paste(z_names, collapse = " + "), "- 1")
  )

  rand_obj <- switch(
    re_structure,
    correlated  = nlme::pdSymm(rand_form),
    independent = nlme::pdDiag(rand_form)
  )

  fixed_form <- stats::as.formula(
    paste0("y ~ s(x, k = ", nbasis, ")")
  )

  fit <- tryCatch(
    {
      fit0 <- mgcv::gamm(
        formula = fixed_form,
        random = list(c = rand_obj),
        data = dat,
        method = method,
        ...
      )
      fit_return <- add_meta(fit0, z_fun_used, z_names, nbasis, re_structure,
                             dat, truncated)
      # check that prediction will work
      predict_eta_gamm(fit_return, dat$c[1], dat$x[1], interval = TRUE, n_samples = 1)
      fit_return
    },
    error = function(e) {
      message("gamm failed with n_re = ", n_re_max_new,
              ". Error: ", e$message)

      if (n_re_max_new <= 1) {
        stop("gamm failed even at n_re = 1")
      }

      fit_mod_gamm(
        data = data,
        nbasis = nbasis,
        z_fun = z_fun,
        re_structure = re_structure,
        method = method,
        n_re_max = n_re_max_new - 1,
        ...
      )
    }
  )

  fit
}

get_subject_ranef_gamm <- function(mod) {
  if (is.null(mod$lme)) {
    stop("mod must contain an lme component.")
  }
  if (is.null(mod$group_var)) {
    stop("mod does not contain group_var.")
  }

  grp <- mod$group_var
  re_all <- nlme::ranef(mod$lme)

  re <- if (is.list(re_all) && !is.data.frame(re_all)) {
    if (!(grp %in% names(re_all))) {
      stop("ranef(mod$lme) returned multiple grouping levels, ",
           "but no component named '", grp, "' was found.")
    }
    re_all[[grp]]
  } else {
    re_all
  }

  re_levels <- rownames(re)
  re_levels <- sub("^.*/", "", re_levels)

  re[[grp]] <- re_levels
  rownames(re) <- NULL

  re
}

#'@export
predict_eta_gamm <- function(mod, c, x, interval = FALSE,
                             level = 0.95, samples = NULL,
                             n_samples = 1000) {
  if (length(c) != length(x)) {
    stop("c and x must have the same length.")
  }
  if (is.null(mod$z_fun)) {
    stop("mod does not contain z_fun.")
  }
  if (is.null(mod$z_names)) {
    stop("mod does not contain z_names.")
  }
  if (is.null(mod$gam) || is.null(mod$lme)) {
    stop("mod must be an object returned by fit_mod_gamm().")
  }
  if (is.null(mod$group_var)) {
    stop("mod does not contain group_var.")
  }
  if (is.null(mod$data_used)) {
    stop("mod does not contain data_used.")
  }

  grp <- mod$group_var
  c <- as.character(c)

  ## random-effects design at prediction points
  Z_pred <- mod$z_fun(x)
  if (is.vector(Z_pred)) {
    Z_pred <- matrix(Z_pred, ncol = 1)
  }
  Z_pred <- as.matrix(Z_pred)

  if (nrow(Z_pred) != length(x)) {
    stop("mod$z_fun(x) must return one row per element of x.")
  }
  if (ncol(Z_pred) != length(mod$z_names)) {
    stop("mod$z_fun(x) returned ", ncol(Z_pred), " columns, but model expects ",
         length(mod$z_names), ".")
  }
  colnames(Z_pred) <- mod$z_names

  ## point prediction
  Xp <- predict(mod$gam, newdata = data.frame(x = x), type = "lpmatrix")
  beta_hat <- stats::coef(mod$gam)
  fixed_est <- as.numeric(Xp %*% beta_hat)

  re <- get_subject_ranef_gamm(mod)

  missing_re_cols <- setdiff(mod$z_names, names(re))
  if (length(missing_re_cols) > 0) {
    stop("Random-effects columns missing from ranef(mod$lme): ",
         paste(missing_re_cols, collapse = ", "))
  }

  idx <- match(c, re[[grp]])
  if (any(is.na(idx))) {
    bad <- unique(c[is.na(idx)])
    stop("Missing grouping levels: ", paste(bad, collapse = ", "))
  }

  U_hat <- as.matrix(re[idx, mod$z_names, drop = FALSE])
  est <- fixed_est + rowSums(U_hat * Z_pred)

  if (!interval) {
    return(est)
  }

  ## --- simulation setup ---
  dat <- mod$data_used
  dat_grp <- as.character(dat[[grp]])

  V_beta <- tryCatch(
    stats::vcov(mod$gam, unconditional = TRUE),
    error = function(e) stats::vcov(mod$gam)
  )

  D <- get_re_cov_gamm(mod)
  sigma2 <- mod$lme$sigma^2

  c_unique <- unique(c)

  subj_info <- setNames(vector("list", length(c_unique)), c_unique)

  for (id in c_unique) {
    idx_dat <- which(dat_grp == id)
    x_i <- dat$x[idx_dat]
    y_i <- dat$y[idx_dat]

    X_i <- predict(mod$gam, newdata = data.frame(x = x_i), type = "lpmatrix")

    Z_i <- mod$z_fun(x_i)
    if (is.vector(Z_i)) {
      Z_i <- matrix(Z_i, ncol = 1)
    }
    Z_i <- as.matrix(Z_i)

    if (ncol(Z_i) != ncol(D)) {
      stop("mod$z_fun returned ", ncol(Z_i),
           " columns for subject ", id,
           ", but model expects ", ncol(D), ".")
    }

    V_post_i <- solve(solve(D) + crossprod(Z_i) / sigma2)
    A_i <- V_post_i %*% t(Z_i) / sigma2

    subj_info[[id]] <- list(
      y = y_i,
      X = X_i,
      rows = which(c == id),
      V_post = V_post_i,
      A = A_i
    )
  }

  ## --- simulation ---
  beta_sim <- mvnfast::rmvn(n_samples, mu = beta_hat, sigma = V_beta)

  if (is.vector(beta_sim)) {
    beta_sim <- matrix(beta_sim, nrow = n_samples)
  }

  fixed_sim <- Xp %*% t(beta_sim)

  eta_sim <- matrix(NA_real_, nrow = length(x), ncol = n_samples)

  for (b in seq_len(n_samples)) {
    beta_b <- beta_sim[b, ]

    for (id in c_unique) {
      info <- subj_info[[id]]

      resid_i <- info$y - as.numeric(info$X %*% beta_b)
      u_mean <- as.numeric(info$A %*% resid_i)

      u_b <- mvnfast::rmvn(1, mu = u_mean, sigma = info$V_post)
      u_b <- as.numeric(u_b)

      rows <- info$rows
      Z_rows <- Z_pred[rows, , drop = FALSE]

      eta_sim[rows, b] <-
        fixed_sim[rows, b] + as.numeric(Z_rows %*% u_b)
    }
  }

  alpha <- (1 - level) / 2

  lower <- apply(eta_sim, 1, stats::quantile, probs = alpha)
  upper <- apply(eta_sim, 1, stats::quantile, probs = 1 - alpha)

  data.frame(
    estimate = est,
    lower = lower,
    upper = upper
  )
}

get_re_cov_gamm <- function(mod) {
  if (is.null(mod$lme)) {
    stop("mod must contain an lme component.")
  }
  if (is.null(mod$z_names)) {
    stop("mod does not contain z_names.")
  }

  reStruct <- mod$lme$modelStruct$reStruct

  block_names <- lapply(reStruct, function(b) nlme::Names(b))

  hit <- vapply(
    block_names,
    function(nm) identical(sort(nm), sort(mod$z_names)),
    logical(1)
  )

  if (sum(hit) != 1) {
    stop("Could not uniquely identify subject random-effects block. ",
         "Block coefficient names were: ",
         paste(vapply(block_names, paste, collapse = ", ", character(1)),
               collapse = " | "))
  }

  ## pdMatrix gives covariance relative to residual variance;
  ## multiply by sigma^2 to get the covariance on the data scale
  sigma2 <- mod$lme$sigma^2
  D_rel <- as.matrix(nlme::pdMatrix(reStruct[[which(hit)]]))
  D <- sigma2 * D_rel

  D
}


get_GP_direct_gamm <- function(mod) {
  if (is.null(mod$gam) || is.null(mod$lme)) {
    stop("mod must be an object returned by fit_mod_gamm().")
  }
  if (is.null(mod$z_fun)) {
    stop("mod does not contain z_fun.")
  }
  if (is.null(mod$z_names)) {
    stop("mod does not contain z_names.")
  }

  D <- get_re_cov_gamm(mod)

  function(x) {
    m <- as.numeric(stats::predict(mod$gam, newdata = data.frame(x = x)))

    Z <- mod$z_fun(x)
    if (is.vector(Z)) {
      Z <- matrix(Z, ncol = 1)
    }
    Z <- as.matrix(Z)

    if (nrow(Z) != length(x)) {
      stop("mod$z_fun(x) must return one row per element of x.")
    }
    if (ncol(Z) != ncol(D)) {
      stop("mod$z_fun(x) returned ", ncol(Z),
           " columns, but the fitted random-effects covariance has dimension ",
           ncol(D), ".")
    }

    colnames(Z) <- mod$z_names
    C <- Z %*% D %*% t(Z)

    list(
      x_poss = x,
      m = m,
      C = C
    )
  }
}

#' @export
get_GP_emp_gamm <- function(mod) {
    get_GP_emp(predict_eta_gamm, c_poss = unique(mod$data$c), mod = mod)
}

#' @export
get_GP_emp_corrected_gamm <- function(mod) {
  if (is.null(mod$gam) || is.null(mod$lme)) {
    stop("mod must be an object returned by fit_mod_gamm().")
  }
  if (is.null(mod$z_fun)) {
    stop("mod does not contain z_fun.")
  }
  if (is.null(mod$z_names)) {
    stop("mod does not contain z_names.")
  }
  if (is.null(mod$group_var)) {
    stop("mod does not contain group_var.")
  }
  if (is.null(mod$data_used)) {
    stop("mod does not contain data_used.")
  }

  grp <- mod$group_var
  dat <- mod$data_used

  ## subject-specific BLUPs
  re <- get_subject_ranef_gamm(mod)

  missing_re_cols <- setdiff(mod$z_names, names(re))
  if (length(missing_re_cols) > 0) {
    stop("Random-effects columns missing from ranef(mod$lme): ",
         paste(missing_re_cols, collapse = ", "))
  }

  U <- as.matrix(re[, mod$z_names, drop = FALSE])
  subj_levels <- as.character(re[[grp]])
  n_subj <- nrow(U)

  ## fitted random-effects covariance D on data scale
  D <- get_re_cov_gamm(mod)

  ## fitted residual variance sigma^2
  sigma2 <- mod$lme$sigma^2

  ## average posterior covariance Var(u_i | y_i)
  ## computed directly from the LMM formula
  V_post_sum <- matrix(0, nrow = ncol(U), ncol = ncol(U))

  dat_grp <- as.character(dat[[grp]])

  for (id in subj_levels) {
    idx <- which(dat_grp == id)
    x_i <- dat$x[idx]

    Z_i <- mod$z_fun(x_i)
    if (is.vector(Z_i)) {
      Z_i <- matrix(Z_i, ncol = 1)
    }
    Z_i <- as.matrix(Z_i)

    if (ncol(Z_i) != ncol(U)) {
      stop("mod$z_fun returned ", ncol(Z_i),
           " columns for subject ", id,
           ", but model expects ", ncol(U), ".")
    }

    ## posterior covariance under R_i = sigma^2 I
    V_i <- solve(solve(D) + crossprod(Z_i) / sigma2)
    V_post_sum <- V_post_sum + V_i
  }

  V_bar <- V_post_sum / n_subj

  function(x) {
    ## fitted smooth/population mean
    f0 <- as.numeric(stats::predict(mod$gam, newdata = data.frame(x = x)))

    ## random-effects design at x
    Z <- mod$z_fun(x)
    if (is.vector(Z)) {
      Z <- matrix(Z, ncol = 1)
    }
    Z <- as.matrix(Z)

    if (nrow(Z) != length(x)) {
      stop("mod$z_fun(x) must return one row per element of x.")
    }
    if (ncol(Z) != ncol(U)) {
      stop("mod$z_fun(x) returned ", ncol(Z),
           " columns, but model expects ", ncol(U), ".")
    }

    colnames(Z) <- mod$z_names

    ## fitted subject-specific trajectories:
    ## MU[i, j] = f0(x_j) + z(x_j)^T u_i_hat
    MU <- sweep(U %*% t(Z), 2, f0, FUN = "+")

    ## empirical mean over subjects
    m <- colMeans(MU)

    ## empirical covariance of fitted trajectories
    MU_cent <- sweep(MU, 2, m, FUN = "-")
    C_emp <- t(MU_cent) %*% MU_cent / n_subj

    ## shrinkage correction
    C_corr <- C_emp + Z %*% V_bar %*% t(Z)

    list(
      x_poss = x,
      m = m,
      C = C_corr
    )
  }
}

#' @export
get_GP_gamm <- function(mod, x) {
    list(Direct = get_GP_direct_gamm(mod)(x),
         Empirical = get_GP_emp_gamm(mod)(x),
         EmpiricalCorrected = get_GP_emp_corrected_gamm(mod)(x))
}


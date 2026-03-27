#'@export
fit_mod_gamm <- function(data, nbasis = 10, z_fun,
                         re_structure = c("correlated", "independent"),
                         method = "REML",
                         ...) {
  re_structure <- match.arg(re_structure)

  req <- c("c", "x", "y")
  miss <- setdiff(req, names(data))
  if (length(miss) > 0) {
    stop("data must contain columns: ", paste(req, collapse = ", "),
         ". Missing: ", paste(miss, collapse = ", "))
  }

  dat <- data
  dat$c <- as.factor(dat$c)

  Z <- z_fun(dat$x)
  if (is.vector(Z)) {
    Z <- matrix(Z, ncol = 1)
  }
  Z <- as.matrix(Z)

  if (nrow(Z) != nrow(dat)) {
    stop("z_fun(data$x) must return one row per row of data.")
  }
  if (ncol(Z) < 1) {
    stop("z_fun(data$x) must return at least one column.")
  }
  if (!is.numeric(Z)) {
    stop("z_fun(data$x) must return a numeric vector or matrix.")
  }
  if (any(!is.finite(Z))) {
    stop("z_fun(data$x) returned non-finite values.")
  }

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

  fit <- mgcv::gamm(
    formula = fixed_form,
    random = list(c = rand_obj),
    data = dat,
    method = method,
    ...
  )

  fit$z_fun <- z_fun
  fit$z_names <- z_names
  fit$nbasis <- nbasis
  fit$re_structure <- re_structure
  fit$group_var <- "c"
  fit$data_used <- dat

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
  Z <- mod$z_fun(x)
  if (is.vector(Z)) {
    Z <- matrix(Z, ncol = 1)
  }
  Z <- as.matrix(Z)

  if (nrow(Z) != length(x)) {
    stop("mod$z_fun(x) must return one row per element of x.")
  }
  if (ncol(Z) != length(mod$z_names)) {
    stop("mod$z_fun(x) returned ", ncol(Z), " columns, but model expects ",
         length(mod$z_names), ".")
  }
  colnames(Z) <- mod$z_names

  ## point prediction: fixed part + BLUP contribution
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
    stop("The following grouping levels were not present in the fitted model: ",
         paste(bad, collapse = ", "))
  }

  U_hat <- as.matrix(re[idx, mod$z_names, drop = FALSE])
  re_contrib <- rowSums(U_hat * Z)
  est <- fixed_est + re_contrib

  if (!interval) {
    return(est)
  }

  ## --- conditional simulation for intervals ---

  ## covariance of gam coefficients
  V_beta <- tryCatch(
    stats::vcov(mod$gam, unconditional = TRUE),
    error = function(e) stats::vcov(mod$gam)
  )

  ## subject random-effects covariance on data scale
  D <- get_re_cov_gamm(mod)
  sigma2 <- mod$lme$sigma^2

  ## need training data to compute posterior Var(u_c | y_c)
  dat <- mod$data_used
  dat_grp <- as.character(dat[[grp]])

  ## unique requested subjects
  c_unique <- unique(c)

  ## posterior means and covariances for each requested subject
  U_hat_by_grp <- setNames(vector("list", length(c_unique)), c_unique)
  V_post_by_grp <- setNames(vector("list", length(c_unique)), c_unique)

  re_match_unique <- match(c_unique, re[[grp]])
  if (any(is.na(re_match_unique))) {
    bad <- unique(c_unique[is.na(re_match_unique)])
    stop("The following grouping levels were not present in the fitted model: ",
         paste(bad, collapse = ", "))
  }

  for (j in seq_along(c_unique)) {
    id <- c_unique[j]

    U_hat_by_grp[[id]] <- as.numeric(
      re[re_match_unique[j], mod$z_names, drop = TRUE]
    )

    idx_dat <- which(dat_grp == id)
    if (length(idx_dat) == 0) {
      stop("No training data found for grouping level ", id, ".")
    }

    Z_i <- mod$z_fun(dat$x[idx_dat])
    if (is.vector(Z_i)) {
      Z_i <- matrix(Z_i, ncol = 1)
    }
    Z_i <- as.matrix(Z_i)

    if (ncol(Z_i) != ncol(D)) {
      stop("mod$z_fun returned ", ncol(Z_i),
           " columns for subject ", id,
           ", but model expects ", ncol(D), ".")
    }

    ## posterior covariance under Gaussian LMM:
    ## Var(u_i | y_i) = (D^{-1} + Z_i^T Z_i / sigma^2)^{-1}
    V_post_by_grp[[id]] <- solve(solve(D) + crossprod(Z_i) / sigma2)
  }

  ## simulate gam coefficients
  beta_sim <- MASS::mvrnorm(
    n = n_samples,
    mu = beta_hat,
    Sigma = V_beta
  )

  ## fixed-part simulations: n_pred x n_samples
  fixed_sim <- Xp %*% t(beta_sim)

  ## simulate random effects for requested subjects
  U_sim_by_grp <- setNames(vector("list", length(c_unique)), c_unique)
  for (id in c_unique) {
    U_sim_by_grp[[id]] <- MASS::mvrnorm(
      n = n_samples,
      mu = U_hat_by_grp[[id]],
      Sigma = V_post_by_grp[[id]]
    )
    if (is.vector(U_sim_by_grp[[id]])) {
      U_sim_by_grp[[id]] <- matrix(U_sim_by_grp[[id]], ncol = length(mod$z_names))
    }
  }

  ## combine fixed and random parts
  eta_sim <- matrix(NA_real_, nrow = length(x), ncol = n_samples)

  for (i in seq_along(x)) {
    id <- c[i]
    z_i <- Z[i, ]
    u_draws <- U_sim_by_grp[[id]]
    re_draws <- as.numeric(u_draws %*% z_i)
    eta_sim[i, ] <- fixed_sim[i, ] + re_draws
  }

  alpha <- (1 - level) / 2
  probs <- c(alpha, 1 - alpha)

  lower <- apply(eta_sim, 1, stats::quantile, probs = probs[1], na.rm = TRUE)
  upper <- apply(eta_sim, 1, stats::quantile, probs = probs[2], na.rm = TRUE)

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


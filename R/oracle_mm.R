#'@export
fit_mod_oracle_mm <- function(data, nbasis, f, ...) {
  x <- data$x
  fx <- f(x)

  if (!is.matrix(fx)) {
    fx <- as.matrix(fx)
  }

  if (nrow(fx) != nrow(data)) {
    stop("f(data$x) must return a matrix with nrow(data) rows.")
  }

  K <- ncol(fx)
  if (K < 1) {
    stop("f(data$x) must return a matrix with at least one column.")
  }

  # Copy data and ensure grouping variable is a factor
  dat <- data
  dat$c <- as.factor(dat$c)

  # Add oracle design columns
  f_names <- paste0("f_oracle_", seq_len(K))
  colnames(fx) <- f_names
  dat[f_names] <- fx

  # Build formula:
  # y ~ s(x, k = nbasis) + s(c, by = f_oracle_1, bs = "re") + ...
  re_terms <- sprintf('s(c, bs = "re", by = %s)', f_names)
  rhs <- c(sprintf("s(x, k = %d)", nbasis), re_terms)
  form <- stats::as.formula(
    paste("y ~", paste(rhs, collapse = " + "))
  )

  fit <- mgcv::bam(
    formula = form,
    data = dat,
    ...
  )

  list(
    fit = fit,
    formula = form,
    data_used = dat,
    f_matrix = fx,
    f_names = f_names,
    f_fun = f
  )
}

#'@export
predict_eta_oracle_mm <- function(mod, c, x, interval = FALSE,
                                  level = 0.95, samples = NULL,
                                  n_samples = 1000) {
  # mod is the list returned by fit_oracle_mm()
  if (!is.list(mod) || is.null(mod$fit) || is.null(mod$f_names)) {
    stop("mod should be the output from fit_oracle_mm().")
  }

  if (length(c) != length(x)) {
    stop("c and x must have the same length.")
  }

  # Recover oracle basis function generator
  f_fun <- mod$f_fun
  if (!is.function(f_fun)) {
    stop("mod does not contain a valid oracle basis function 'f_fun'. Re-fit using fit_oracle_mm() storing f.")
  }

  fx <- f_fun(x)
  if (!is.matrix(fx)) {
    fx <- as.matrix(fx)
  }

  if (nrow(fx) != length(x)) {
    stop("mod$f_fun(x) must return a matrix with length(x) rows.")
  }

  if (ncol(fx) != length(mod$f_names)) {
    stop("mod$f_fun(x) returned the wrong number of columns.")
  }

  colnames(fx) <- mod$f_names

  newdata <- data.frame(
    c = as.factor(c),
    x = x
  )
  newdata[mod$f_names] <- fx

  # Align factor levels with training data if available
  if (!is.null(mod$data_used) && "c" %in% names(mod$data_used)) {
    newdata$c <- factor(newdata$c, levels = levels(mod$data_used$c))
  }

  pred <- mgcv:::predict.gam(mod$fit, newdata = newdata, se.fit = interval)

  if (interval) {
    alpha <- (1 - level) / 2
    h <- qnorm(1 - alpha)
    return(data.frame(
      estimate = pred$fit,
      lower = pred$fit - h * pred$se.fit,
      upper = pred$fit + h * pred$se.fit
    ))
  } else {
    return(pred)
  }
}

get_GP_fpc_oracle_mm <- function(mod) {
  if (!is.list(mod) || is.null(mod$fit) || is.null(mod$f_fun) || is.null(mod$f_names)) {
    stop("mod should be the output from fit_oracle_mm().")
  }

  fit <- mod$fit
  f_fun <- mod$f_fun
  f_names <- mod$f_names

  ## Find the random-effect smooths corresponding to the oracle columns
  smooths <- fit$smooth
  re_idx <- which(vapply(smooths, inherits, logical(1), what = "random.effect"))

  if (length(re_idx) != length(f_names)) {
    stop("Could not match the random-effect smooths to the oracle columns.")
  }

  ## Try to match each oracle column to its random-effect smooth
  ## For bs = "re" with by = f_oracle_k, the smooth object usually stores the by-variable name
  re_map <- integer(length(f_names))

  for (k in seq_along(f_names)) {
    hits <- which(vapply(
      re_idx,
      function(j) {
        sm <- smooths[[j]]
        by_ok <- !is.null(sm$by) && identical(sm$by, f_names[k])
        label_ok <- !is.null(sm$label) && grepl(f_names[k], sm$label, fixed = TRUE)
        by_ok || label_ok
      },
      logical(1)
    ))

    if (length(hits) != 1) {
      stop("Could not uniquely identify the random-effect smooth for ", f_names[k], ".")
    }

    re_map[k] <- re_idx[hits]
  }

  ## For random-effect smooths in mgcv, Var(b_k) = scale / sp_k
  ## so sd(b_k) = sqrt(scale / sp_k)
  scale_hat <- fit$sig2
  sp_hat <- fit$sp[sapply(smooths[re_map], function(sm) sm$first.sp)]
  sd_hat <- sqrt(scale_hat / sp_hat)

  ## Population mean function: predict excluding all random-effect smooths
  re_labels <- vapply(smooths[re_map], function(sm) sm$label, character(1))

  f0 <- function(x) {
    newdata <- data.frame(
      x = x,
      c = factor(rep(NA, length(x)), levels = levels(mod$data_used$c))
    )

    fx <- f_fun(x)
    if (!is.matrix(fx)) {
      fx <- as.matrix(fx)
    }
    colnames(fx) <- f_names
    newdata[f_names] <- fx

    as.numeric(predict(fit, newdata = newdata, exclude = re_labels))
  }

  ## Covariance components scaled by estimated random-effect sds
  f <- function(x) {
    fx <- f_fun(x)
    if (!is.matrix(fx)) {
      fx <- as.matrix(fx)
    }

    if (ncol(fx) != length(sd_hat)) {
      stop("f_fun(x) returned the wrong number of columns.")
    }

    sweep(fx, 2, sd_hat, "*")
  }

  get_GP_fpc(f0 = f0, f = f)
}

get_GP_emp_oracle_mm <- function(mod) {
    get_GP_emp(predict_eta_oracle_mm, c_poss = unique(mod$data_used$c), mod = mod)
}

#' @export
get_GP_oracle_mm <- function(mod, x) {
    list(FPC = get_GP_fpc_oracle_mm(mod)(x),
         Empirical = get_GP_emp_oracle_mm(mod)(x))
}

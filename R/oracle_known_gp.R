#' Construct a known finite-rank Gaussian process oracle
#'
#' The model is
#'   mu_c(x) = f0(x) + sum_k u_ck f_k(x),
#'   u_c ~ N(0, I),
#'   y_cj = mu_c(x_cj) + eps_cj,
#'   eps_cj ~ N(0, sigma^2).
#'
#' @export
make_oracle_gp_from_fpc <- function(f0, f, sigma, K = NULL) {
    if (!is.function(f0)) stop("f0 must be a function")
    if (!is.function(f)) stop("f must be a function")
    if (!is.numeric(sigma) || length(sigma) != 1 || sigma <= 0) {
        stop("sigma must be a positive scalar")
    }

    structure(
        list(
            type = "fpc",
            f0 = f0,
            f = f,
            sigma = sigma,
            K = K
        ),
        class = "oracle_known_gp_spec"
    )
}


eval_oracle_f <- function(spec, x) {
    F <- spec$f(x)

    if (is.null(dim(F))) {
        ## If x is scalar and f(x) returns a vector, interpret as one row
        ## with one entry per component. Otherwise interpret as one component.
        if (length(x) == 1) {
            F <- matrix(F, nrow = 1)
        } else {
            F <- matrix(F, ncol = 1)
        }
    }

    F <- as.matrix(F)

    ## Defensive correction if a component-by-point matrix was returned.
    if (nrow(F) != length(x) && ncol(F) == length(x)) {
        F <- t(F)
    }

    if (nrow(F) != length(x)) {
        stop("f(x) must return a matrix with one row per x value")
    }

    F
}


eval_oracle_mean <- function(spec, x) {
    as.numeric(spec$f0(x))
}


eval_oracle_cov <- function(spec, x1, x2 = x1) {
    F1 <- eval_oracle_f(spec, x1)
    F2 <- eval_oracle_f(spec, x2)

    F1 %*% t(F2)
}


solve_posdef <- function(A, B) {
    ## Use Cholesky when possible, but fall back to solve() if needed.
    tryCatch({
        R <- chol(A)
        B_mat <- as.matrix(B)
        out <- backsolve(R, forwardsolve(t(R), B_mat))
        if (is.null(dim(B)) || is.vector(B)) as.numeric(out) else out
    }, error = function(e) {
        solve(A, B)
    })
}


#' Fit the known-GP oracle
#'
#' No parameters are estimated: this just stores the data and the known GP.
#'
#' @export
fit_mod_oracle_known_gp <- function(data, oracle_spec) {
    if (is.null(oracle_spec)) {
        stop("oracle_spec is NULL; this method is only available when the true GP is known")
    }

    structure(
        list(
            data = data,
            oracle_spec = oracle_spec
        ),
        class = "oracle_known_gp"
    )
}


posterior_oracle_known_gp_one_c <- function(mod, c, x, interval = FALSE,
                                            level = 0.95) {
    spec <- mod$oracle_spec
    data_c <- mod$data[mod$data$c == c, , drop = FALSE]

    if (nrow(data_c) == 0) {
        stop("No observations found for cluster ", c)
    }

    x_obs <- data_c$x
    y_obs <- data_c$y

    m_obs <- eval_oracle_mean(spec, x_obs)
    m_pred <- eval_oracle_mean(spec, x)

    K_oo <- eval_oracle_cov(spec, x_obs, x_obs)
    K_po <- eval_oracle_cov(spec, x, x_obs)

    V_y <- K_oo + spec$sigma^2 * diag(length(x_obs))

    alpha <- solve_posdef(V_y, y_obs - m_obs)
    estimate <- m_pred + as.numeric(K_po %*% alpha)

    if (!interval) {
        return(estimate)
    }

    K_pp <- eval_oracle_cov(spec, x, x)
    V_post <- K_pp - K_po %*% solve_posdef(V_y, t(K_po))
    V_post <- (V_post + t(V_post)) / 2

    se <- sqrt(pmax(diag(V_post), 0))
    q <- stats::qnorm((1 + level) / 2)

    data.frame(
        estimate = estimate,
        lower = estimate - q * se,
        upper = estimate + q * se
    )
}


#' Predict individual trajectories under the known-GP oracle
#'
#' Intervals are for the latent mean trajectory mu_c(x), not for a new noisy
#' observation.
#'
#' @export
predict_eta_oracle_known_gp <- function(mod, c, x, interval = FALSE,
                                        level = 0.95) {
    if (length(c) != length(x)) {
        stop("c and x must have the same length")
    }

    cluster_groups <- split(seq_along(x), c)

    if (!interval) {
        out <- rep(NA_real_, length(x))

        for (cc in names(cluster_groups)) {
            ind <- cluster_groups[[cc]]
            out[ind] <- posterior_oracle_known_gp_one_c(
                mod = mod,
                c = as.integer(cc),
                x = x[ind],
                interval = FALSE,
                level = level
            )
        }

        return(out)
    }

    out <- data.frame(
        estimate = rep(NA_real_, length(x)),
        lower = rep(NA_real_, length(x)),
        upper = rep(NA_real_, length(x))
    )

    for (cc in names(cluster_groups)) {
        ind <- cluster_groups[[cc]]
        out[ind, ] <- posterior_oracle_known_gp_one_c(
            mod = mod,
            c = as.integer(cc),
            x = x[ind],
            interval = TRUE,
            level = level
        )
    }

    out
}


#' Return the known population GP
#'
#' This is useful for checking, but I would usually not include this as a
#' population-level comparator in the main plots, because it would be the
#' exact true GP rather than a finite-d oracle benchmark.
#'
#' @export
get_GP_oracle_known_gp <- function(mod, x) {
    spec <- mod$oracle_spec

    list(
        Known = list(
            x_poss = x,
            m = eval_oracle_mean(spec, x),
            C = eval_oracle_cov(spec, x, x)
        )
    )
}

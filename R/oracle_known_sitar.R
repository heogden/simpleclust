#' Construct a known SITAR oracle
#'
#' The model is
#'   y_cj = alpha_c + h((x_cj - beta_c) / exp(-gamma_c)) + eps_cj,
#'   u_c = (alpha_c, beta_c, gamma_c) ~ N(mean_re, Cov_re),
#'   eps_cj ~ N(0, sigma^2).
#'
#' The oracle predicts individual trajectories using the true population model,
#' but still infers the individual random effects from the observed data.
#'
#' @export
make_oracle_sitar_spec <- function(h, mean_re, Cov_re, sigma) {
    if (!is.function(h)) {
        stop("h must be a function")
    }

    if (!is.numeric(mean_re) || length(mean_re) != 3) {
        stop("mean_re must be a numeric vector of length 3")
    }

    if (!is.matrix(Cov_re) || any(dim(Cov_re) != c(3, 3))) {
        stop("Cov_re must be a 3 by 3 covariance matrix")
    }

    if (!is.numeric(sigma) || length(sigma) != 1 || sigma <= 0) {
        stop("sigma must be a positive scalar")
    }

    structure(
        list(
            type = "sitar",
            h = h,
            mean_re = mean_re,
            Cov_re = Cov_re,
            sigma = sigma
        ),
        class = "oracle_sitar_spec"
    )
}


eval_oracle_sitar_mu <- function(spec, x, u) {
    u <- as.numeric(u)

    if (length(u) != 3) {
        stop("u must have length 3")
    }

    alpha <- u[1]
    beta <- u[2]
    gamma <- u[3]

    as.numeric(alpha + spec$h((x - beta) / exp(-gamma)))
}


make_posdef <- function(A, min_eigen = 1e-8) {
    A <- as.matrix(A)
    A <- (A + t(A)) / 2

    ee <- eigen(A, symmetric = TRUE)
    vals <- pmax(ee$values, min_eigen)

    out <- ee$vectors %*% diag(vals, length(vals)) %*% t(ee$vectors)
    (out + t(out)) / 2
}


rmvnorm_chol <- function(n, mean, Sigma, min_eigen = 1e-8) {
    q <- length(mean)
    Sigma <- make_posdef(Sigma, min_eigen = min_eigen)
    R <- chol(Sigma)

    Z <- matrix(stats::rnorm(n * q), nrow = n, ncol = q)
    sweep(Z %*% R, 2, mean, "+")
}


log_dmvnorm_chol <- function(x, mean, Sigma, min_eigen = 1e-8) {
    x <- as.numeric(x)
    mean <- as.numeric(mean)

    Sigma <- make_posdef(Sigma, min_eigen = min_eigen)
    R <- chol(Sigma)
    z <- forwardsolve(t(R), x - mean)

    q <- length(x)
    logdet <- 2 * sum(log(diag(R)))

    -0.5 * (q * log(2 * pi) + logdet + sum(z^2))
}


log_sum_exp <- function(x) {
    m <- max(x)

    if (!is.finite(m)) {
        return(m)
    }

    m + log(sum(exp(x - m)))
}


normalise_log_weights <- function(logw) {
    lse <- log_sum_exp(logw)

    if (!is.finite(lse)) {
        stop("Could not normalise posterior weights: all log weights are non-finite")
    }

    exp(logw - lse)
}


weighted_quantile <- function(x, w, probs) {
    keep <- is.finite(x) & is.finite(w) & w >= 0
    x <- x[keep]
    w <- w[keep]

    if (length(x) == 0 || sum(w) <= 0) {
        return(rep(NA_real_, length(probs)))
    }

    ord <- order(x)
    x <- x[ord]
    w <- w[ord] / sum(w)

    cw <- cumsum(w)

    stats::approx(
        x = cw,
        y = x,
        xout = probs,
        method = "linear",
        rule = 2,
        ties = "ordered"
    )$y
}


log_post_oracle_sitar <- function(u, spec, x_obs, y_obs) {
    mu_obs <- eval_oracle_sitar_mu(spec, x_obs, u)

    loglik <- sum(stats::dnorm(
        y_obs,
        mean = mu_obs,
        sd = spec$sigma,
        log = TRUE
    ))

    logprior <- log_dmvnorm_chol(
        u,
        mean = spec$mean_re,
        Sigma = spec$Cov_re
    )

    loglik + logprior
}


neg_log_post_oracle_sitar <- function(u, spec, x_obs, y_obs) {
    -log_post_oracle_sitar(
        u = u,
        spec = spec,
        x_obs = x_obs,
        y_obs = y_obs
    )
}


cov_from_hessian <- function(H, fallback, min_eigen = 1e-6) {
    if (is.null(H) || any(!is.finite(H))) {
        return(make_posdef(fallback, min_eigen = min_eigen))
    }

    H <- as.matrix(H)
    H <- (H + t(H)) / 2

    ee <- eigen(H, symmetric = TRUE)
    vals <- pmax(ee$values, min_eigen)

    out <- ee$vectors %*% diag(1 / vals, length(vals)) %*% t(ee$vectors)
    make_posdef(out, min_eigen = min_eigen)
}


fit_oracle_sitar_posterior_one_c <- function(data_c, spec, n_draws,
                                             proposal_scale = 1.5,
                                             min_eigen = 1e-6,
                                             maxit = 500) {
    x_obs <- data_c$x
    y_obs <- data_c$y

    opt <- stats::optim(
        par = spec$mean_re,
        fn = neg_log_post_oracle_sitar,
        spec = spec,
        x_obs = x_obs,
        y_obs = y_obs,
        method = "BFGS",
        hessian = TRUE,
        control = list(maxit = maxit)
    )

    proposal_mean <- opt$par
    proposal_cov <- cov_from_hessian(
        opt$hessian,
        fallback = spec$Cov_re,
        min_eigen = min_eigen
    )
    proposal_cov <- proposal_scale^2 * proposal_cov

    u_draws <- rmvnorm_chol(
        n = n_draws,
        mean = proposal_mean,
        Sigma = proposal_cov,
        min_eigen = min_eigen
    )

    logw <- vapply(
        seq_len(nrow(u_draws)),
        function(m) {
            u <- u_draws[m, ]

            logtarget <- log_post_oracle_sitar(
                u = u,
                spec = spec,
                x_obs = x_obs,
                y_obs = y_obs
            )

            logproposal <- log_dmvnorm_chol(
                u,
                mean = proposal_mean,
                Sigma = proposal_cov,
                min_eigen = min_eigen
            )

            logtarget - logproposal
        },
        numeric(1)
    )

    weights <- normalise_log_weights(logw)

    list(
        u_draws = u_draws,
        weights = weights,
        ess = 1 / sum(weights^2),
        posterior_mode = proposal_mean,
        proposal_cov = proposal_cov,
        optim_convergence = opt$convergence,
        optim_value = opt$value,
        optim_message = opt$message
    )
}


#' Fit the known-SITAR oracle
#'
#' No population parameters are estimated. For each cluster, the posterior
#' distribution of the random effects is approximated by adaptive importance
#' sampling centred at the posterior mode under the true SITAR population model.
#'
#' @export
fit_mod_oracle_known_sitar <- function(data, oracle_spec,
                                       n_draws = 5000,
                                       seed = NULL,
                                       proposal_scale = 1.5,
                                       min_eigen = 1e-6,
                                       maxit = 500) {
    if (is.null(oracle_spec)) {
        stop("oracle_spec is NULL; this method is only available when the true SITAR process is known")
    }

    if (!inherits(oracle_spec, "oracle_sitar_spec")) {
        stop("oracle_spec must be created by make_oracle_sitar_spec()")
    }

    if (!all(c("c", "x", "y") %in% names(data))) {
        stop("data must contain columns c, x and y")
    }

    if (!is.numeric(n_draws) || length(n_draws) != 1 || n_draws <= 0) {
        stop("n_draws must be a positive integer")
    }

    n_draws <- as.integer(n_draws)

    if (!is.null(seed)) {
        old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
            get(".Random.seed", envir = .GlobalEnv)
        } else {
            NULL
        }

        on.exit({
            if (is.null(old_seed)) {
                if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
                    rm(".Random.seed", envir = .GlobalEnv)
                }
            } else {
                assign(".Random.seed", old_seed, envir = .GlobalEnv)
            }
        }, add = TRUE)

        set.seed(seed)
    }

    clusters <- unique(data$c)
    posterior_list <- vector("list", length(clusters))
    names(posterior_list) <- as.character(clusters)

    for (cc in clusters) {
        data_c <- data[
            as.character(data$c) == as.character(cc),
            ,
            drop = FALSE
        ]

        posterior_list[[as.character(cc)]] <- fit_oracle_sitar_posterior_one_c(
            data_c = data_c,
            spec = oracle_spec,
            n_draws = n_draws,
            proposal_scale = proposal_scale,
            min_eigen = min_eigen,
            maxit = maxit
        )
    }

    structure(
        list(
            data = data,
            oracle_spec = oracle_spec,
            n_draws = n_draws,
            proposal_scale = proposal_scale,
            min_eigen = min_eigen,
            maxit = maxit,
            posteriors = posterior_list
        ),
        class = "oracle_known_sitar"
    )
}


get_oracle_sitar_posterior <- function(mod, c_value) {
    post <- mod$posteriors[[as.character(c_value)]]

    if (is.null(post)) {
        stop("No posterior approximation found for cluster ", c_value)
    }

    post
}


posterior_oracle_known_sitar_one_c <- function(mod, c_value, x,
                                               interval = FALSE,
                                               level = 0.95) {
    spec <- mod$oracle_spec
    post <- get_oracle_sitar_posterior(mod, c_value)

    mu_pred_draws <- vapply(
        seq_len(nrow(post$u_draws)),
        function(m) {
            eval_oracle_sitar_mu(
                spec = spec,
                x = x,
                u = post$u_draws[m, ]
            )
        },
        numeric(length(x))
    )

    if (is.null(dim(mu_pred_draws))) {
        estimate <- sum(mu_pred_draws * post$weights)
    } else {
        estimate <- as.numeric(mu_pred_draws %*% post$weights)
    }

    if (!interval) {
        return(estimate)
    }

    probs <- c((1 - level) / 2, (1 + level) / 2)

    if (is.null(dim(mu_pred_draws))) {
        qs <- weighted_quantile(mu_pred_draws, post$weights, probs = probs)

        return(data.frame(
            estimate = estimate,
            lower = qs[1],
            upper = qs[2]
        ))
    }

    qs <- t(apply(
        mu_pred_draws,
        1,
        weighted_quantile,
        w = post$weights,
        probs = probs
    ))

    data.frame(
        estimate = estimate,
        lower = qs[, 1],
        upper = qs[, 2]
    )
}


#' Predict individual trajectories under the known-SITAR oracle
#'
#' The point prediction is E{mu_c(x) | y_c, x_c} under the true SITAR
#' population model, approximated by adaptive importance sampling over the
#' random effects. Intervals, when requested, are posterior quantile intervals
#' for the latent trajectory mu_c(x), not intervals for a future noisy
#' observation.
#'
#' @export
predict_eta_oracle_known_sitar <- function(mod, c, x,
                                           interval = FALSE,
                                           level = 0.95) {
    if (length(c) != length(x)) {
        stop("c and x must have the same length")
    }

    cluster_groups <- split(seq_along(x), as.character(c))

    if (!interval) {
        out <- rep(NA_real_, length(x))

        for (cc in names(cluster_groups)) {
            ind <- cluster_groups[[cc]]

            out[ind] <- posterior_oracle_known_sitar_one_c(
                mod = mod,
                c_value = cc,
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

        out[ind, ] <- posterior_oracle_known_sitar_one_c(
            mod = mod,
            c_value = cc,
            x = x[ind],
            interval = TRUE,
            level = level
        )
    }

    out
}


#' Effective sample sizes for the known-SITAR oracle posterior weights
#'
#' This is useful for checking whether the adaptive importance sampler is
#' adequate. Values close to n_draws are excellent; very small values suggest
#' that n_draws or proposal_scale may need increasing.
#'
#' @export
ess_oracle_known_sitar <- function(mod) {
    data.frame(
        c = names(mod$posteriors),
        ess = vapply(
            mod$posteriors,
            function(post) post$ess,
            numeric(1)
        ),
        optim_convergence = vapply(
            mod$posteriors,
            function(post) post$optim_convergence,
            numeric(1)
        )
    )
}


#' Posterior mean random effects for the known-SITAR oracle
#'
#' These are not used directly for the trajectory prediction, which averages
#' mu(x; u) over the posterior distribution of u, but they are useful for
#' diagnostics.
#'
#' @export
posterior_mean_u_oracle_known_sitar <- function(mod) {
    clusters <- names(mod$posteriors)

    out <- lapply(
        clusters,
        function(cc) {
            post <- mod$posteriors[[cc]]
            u_hat <- as.numeric(t(post$u_draws) %*% post$weights)

            data.frame(
                c = cc,
                alpha = u_hat[1],
                beta = u_hat[2],
                gamma = u_hat[3]
            )
        }
    )

    do.call(rbind, out)
}

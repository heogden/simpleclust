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


prepare_mvn_component <- function(mean, Sigma, mode_index, scale,
                                  min_eigen = 1e-8) {
    Sigma <- make_posdef(Sigma, min_eigen = min_eigen)
    R <- chol(Sigma)

    list(
        mean = as.numeric(mean),
        Sigma = Sigma,
        R = R,
        logdet = 2 * sum(log(diag(R))),
        mode_index = mode_index,
        scale = scale
    )
}


log_dmvnorm_prepared <- function(x, component) {
    x <- as.numeric(x)
    z <- forwardsolve(t(component$R), x - component$mean)
    q <- length(x)

    -0.5 * (q * log(2 * pi) + component$logdet + sum(z^2))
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


validate_true_u <- function(true_u) {
    if (is.null(true_u)) {
        return(NULL)
    }

    true_u <- as.data.frame(true_u)
    required_cols <- c("c", "alpha", "beta", "gamma")
    missing_cols <- setdiff(required_cols, names(true_u))

    if (length(missing_cols) > 0) {
        stop(
            "true_u must contain columns c, alpha, beta and gamma; missing ",
            paste(missing_cols, collapse = ", ")
        )
    }

    if (anyDuplicated(as.character(true_u$c))) {
        stop("true_u must contain exactly one row per cluster")
    }

    if (any(!is.finite(as.matrix(true_u[, c("alpha", "beta", "gamma")]))) ) {
        stop("true_u contains non-finite alpha, beta or gamma values")
    }

    true_u
}


optimise_oracle_sitar_from_start <- function(start, start_label,
                                             spec, x_obs, y_obs,
                                             maxit = 500) {
    opt <- tryCatch(
        stats::optim(
            par = as.numeric(start),
            fn = neg_log_post_oracle_sitar,
            spec = spec,
            x_obs = x_obs,
            y_obs = y_obs,
            method = "BFGS",
            hessian = TRUE,
            control = list(maxit = maxit)
        ),
        error = function(e) NULL
    )

    if (is.null(opt) ||
        any(!is.finite(opt$par)) ||
        !is.finite(opt$value)) {
        return(NULL)
    }

    list(
        start = as.numeric(start),
        start_label = start_label,
        par = as.numeric(opt$par),
        hessian = opt$hessian,
        convergence = opt$convergence,
        value = opt$value,
        message = opt$message
    )
}


deduplicate_oracle_sitar_modes <- function(mode_fits, mode_tol = 1e-3) {
    if (length(mode_fits) <= 1) {
        return(mode_fits)
    }

    ord <- order(vapply(mode_fits, function(x) x$value, numeric(1)))
    mode_fits <- mode_fits[ord]
    kept <- list()

    for (fit in mode_fits) {
        is_duplicate <- any(vapply(
            kept,
            function(existing) {
                max(abs(fit$par - existing$par)) <= mode_tol
            },
            logical(1)
        ))

        if (!is_duplicate) {
            kept[[length(kept) + 1]] <- fit
        }
    }

    kept
}


build_oracle_sitar_proposal_components <- function(mode_fits, spec,
                                                    proposal_scale,
                                                    min_eigen = 1e-6) {
    components <- list()

    for (mode_index in seq_along(mode_fits)) {
        mode_fit <- mode_fits[[mode_index]]
        cov_base <- cov_from_hessian(
            mode_fit$hessian,
            fallback = spec$Cov_re,
            min_eigen = min_eigen
        )

        for (scale in proposal_scale) {
            components[[length(components) + 1]] <- prepare_mvn_component(
                mean = mode_fit$par,
                Sigma = scale^2 * cov_base,
                mode_index = mode_index,
                scale = scale,
                min_eigen = min_eigen
            )
        }
    }

    components
}


sample_oracle_sitar_proposal <- function(n, components, probs = NULL,
                                         min_eigen = 1e-8) {
    n_components <- length(components)

    if (is.null(probs)) {
        probs <- rep(1 / n_components, n_components)
    }

    component_id <- sample(
        seq_len(n_components),
        size = n,
        replace = TRUE,
        prob = probs
    )

    q <- length(components[[1]]$mean)
    draws <- matrix(NA_real_, nrow = n, ncol = q)

    for (k in seq_len(n_components)) {
        ind <- which(component_id == k)

        if (length(ind) > 0) {
            draws[ind, ] <- rmvnorm_chol(
                n = length(ind),
                mean = components[[k]]$mean,
                Sigma = components[[k]]$Sigma,
                min_eigen = min_eigen
            )
        }
    }

    list(
        u_draws = draws,
        component = component_id,
        probs = probs
    )
}


log_oracle_sitar_proposal_mixture <- function(u, components, probs) {
    log_terms <- vapply(
        seq_along(components),
        function(k) {
            log(probs[k]) + log_dmvnorm_prepared(u, components[[k]])
        },
        numeric(1)
    )

    log_sum_exp(log_terms)
}


fit_oracle_sitar_posterior_one_c <- function(
        data_c,
        spec,
        n_draws,
        proposal_scale = c(0.75, 1, 1.5, 2),
        true_u_c = NULL,
        use_true_u_start = FALSE,
        mode_tol = 1e-3,
        mode_logpost_drop = 30,
        min_eigen = 1e-6,
        maxit = 500) {
    x_obs <- data_c$x
    y_obs <- data_c$y

    proposal_scale <- as.numeric(proposal_scale)

    if (any(!is.finite(proposal_scale)) || any(proposal_scale <= 0)) {
        stop("proposal_scale must contain positive finite values")
    }

    if (!is.numeric(mode_logpost_drop) ||
        length(mode_logpost_drop) != 1 ||
        !is.finite(mode_logpost_drop) ||
        mode_logpost_drop < 0) {
        stop("mode_logpost_drop must be a non-negative finite scalar")
    }

    starts <- list(prior_mean = spec$mean_re)

    if (use_true_u_start) {
        if (is.null(true_u_c)) {
            stop("use_true_u_start is TRUE but true_u_c is NULL")
        }

        starts$true_u <- as.numeric(true_u_c)
    }

    mode_fits <- lapply(
        names(starts),
        function(start_label) {
            optimise_oracle_sitar_from_start(
                start = starts[[start_label]],
                start_label = start_label,
                spec = spec,
                x_obs = x_obs,
                y_obs = y_obs,
                maxit = maxit
            )
        }
    )

    mode_fits <- Filter(Negate(is.null), mode_fits)

    if (length(mode_fits) == 0) {
        stop("All Oracle-SITAR posterior optimisations failed for cluster ", data_c$c[1])
    }

    mode_fits <- deduplicate_oracle_sitar_modes(
        mode_fits,
        mode_tol = mode_tol
    )

    mode_logpost <- -vapply(mode_fits, function(x) x$value, numeric(1))
    best_logpost <- max(mode_logpost)
    logpost_gap <- best_logpost - mode_logpost
    retain_mode <- logpost_gap <= mode_logpost_drop

    ## Only modes with posterior height reasonably close to the best mode are
    ## used to construct the importance proposal. All modes remain recorded in
    ## posterior_modes for diagnostics.
    proposal_mode_fits <- mode_fits[retain_mode]

    proposal_components <- build_oracle_sitar_proposal_components(
        mode_fits = proposal_mode_fits,
        spec = spec,
        proposal_scale = proposal_scale,
        min_eigen = min_eigen
    )

    prop <- sample_oracle_sitar_proposal(
        n = n_draws,
        components = proposal_components,
        min_eigen = min_eigen
    )

    u_draws <- prop$u_draws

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

            logproposal <- log_oracle_sitar_proposal_mixture(
                u = u,
                components = proposal_components,
                probs = prop$probs
            )

            logtarget - logproposal
        },
        numeric(1)
    )

    weights <- normalise_log_weights(logw)
    best_mode_index <- which.max(mode_logpost)
    best_mode <- mode_fits[[best_mode_index]]

    mode_table <- data.frame(
        mode = seq_along(mode_fits),
        start_label = vapply(mode_fits, function(x) x$start_label, character(1)),
        alpha = vapply(mode_fits, function(x) x$par[1], numeric(1)),
        beta = vapply(mode_fits, function(x) x$par[2], numeric(1)),
        gamma = vapply(mode_fits, function(x) x$par[3], numeric(1)),
        log_posterior = mode_logpost,
        logpost_gap = logpost_gap,
        retained_in_proposal = retain_mode,
        optim_convergence = vapply(mode_fits, function(x) x$convergence, numeric(1)),
        stringsAsFactors = FALSE
    )

    list(
        u_draws = u_draws,
        weights = weights,
        ess = 1 / sum(weights^2),
        posterior_mode = best_mode$par,
        posterior_modes = mode_table,
        n_modes = sum(retain_mode),
        n_modes_found = nrow(mode_table),
        proposal_scale = proposal_scale,
        mode_logpost_drop = mode_logpost_drop,
        proposal_components = proposal_components,
        proposal_component = prop$component,
        proposal_component_probs = prop$probs,
        true_u_start = if (use_true_u_start) as.numeric(true_u_c) else NULL,
        true_u_start_used = use_true_u_start,
        optim_convergence = best_mode$convergence,
        optim_value = best_mode$value,
        optim_message = best_mode$message
    )
}


#' Fit the known-SITAR oracle
#'
#' No population parameters are estimated. For each cluster, the posterior
#' distribution of the random effects is approximated by adaptive importance
#' sampling. By default, optimisation is started at the population mean. For
#' simulation studies, the realised random effects can optionally be supplied
#' and used as an additional optimisation starting point. They are used only to
#' construct the importance proposal and do not change the posterior target.
#'
#' @param data Data frame containing columns `c`, `x` and `y`.
#' @param oracle_spec True SITAR population model created by
#'   [make_oracle_sitar_spec()].
#' @param true_u Optional data frame containing one row per cluster and columns
#'   `c`, `alpha`, `beta` and `gamma`.
#' @param use_true_u_start If `TRUE`, use the realised random effects in
#'   `true_u` as an additional optimisation starting point for each cluster.
#' @param n_draws Number of adaptive importance-sampling draws per cluster.
#' @param seed Optional random seed.
#' @param proposal_scale Positive scale or vector of scales used to construct
#'   Gaussian proposal components around each distinct posterior mode found.
#' @param mode_tol Maximum absolute parameter difference for treating two
#'   optimised modes as duplicates.
#' @param mode_logpost_drop Retain an optimised mode in the importance proposal
#'   only if its log posterior is within this many units of the best mode.
#'   All optimised modes are still stored for diagnostics.
#' @param min_eigen Minimum eigenvalue used when repairing covariance matrices.
#' @param maxit Maximum number of BFGS iterations for each optimisation start.
#'
#' @export
fit_mod_oracle_known_sitar <- function(
        data,
        oracle_spec,
        true_u = NULL,
        use_true_u_start = FALSE,
        n_draws = 5000,
        seed = NULL,
        proposal_scale = c(0.75, 1, 1.5, 2),
        mode_tol = 1e-3,
        mode_logpost_drop = 30,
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
    true_u <- validate_true_u(true_u)

    if (use_true_u_start && is.null(true_u)) {
        stop("use_true_u_start is TRUE, so true_u must be supplied")
    }

    clusters <- unique(data$c)

    if (use_true_u_start) {
        missing_clusters <- setdiff(
            as.character(clusters),
            as.character(true_u$c)
        )

        if (length(missing_clusters) > 0) {
            stop(
                "true_u is missing clusters: ",
                paste(missing_clusters, collapse = ", ")
            )
        }
    }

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

    posterior_list <- vector("list", length(clusters))
    names(posterior_list) <- as.character(clusters)

    for (cc in clusters) {
        cc_chr <- as.character(cc)

        data_c <- data[
            as.character(data$c) == cc_chr,
            ,
            drop = FALSE
        ]

        true_u_c <- NULL

        if (use_true_u_start) {
            true_u_row <- true_u[
                as.character(true_u$c) == cc_chr,
                c("alpha", "beta", "gamma"),
                drop = FALSE
            ]

            true_u_c <- as.numeric(unlist(true_u_row[1, ], use.names = FALSE))
        }

        posterior_list[[cc_chr]] <- fit_oracle_sitar_posterior_one_c(
            data_c = data_c,
            spec = oracle_spec,
            n_draws = n_draws,
            proposal_scale = proposal_scale,
            true_u_c = true_u_c,
            use_true_u_start = use_true_u_start,
            mode_tol = mode_tol,
            mode_logpost_drop = mode_logpost_drop,
            min_eigen = min_eigen,
            maxit = maxit
        )
    }

    structure(
        list(
            data = data,
            oracle_spec = oracle_spec,
            true_u = true_u,
            use_true_u_start = use_true_u_start,
            n_draws = n_draws,
            proposal_scale = proposal_scale,
            mode_tol = mode_tol,
            mode_logpost_drop = mode_logpost_drop,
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
#' that n_draws or the proposal mixture may need improving.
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
        n_modes = vapply(
            mod$posteriors,
            function(post) post$n_modes,
            integer(1)
        ),
        n_modes_found = vapply(
            mod$posteriors,
            function(post) post$n_modes_found,
            integer(1)
        ),
        true_u_start_used = vapply(
            mod$posteriors,
            function(post) post$true_u_start_used,
            logical(1)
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

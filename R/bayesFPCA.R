`%||%` <- function(x, y) {
    if (is.null(x)) y else x
}


normalise_x_bayesFPCA <- function(mod_full, x) {
    x_min <- mod_full$norm$x_min
    x_max <- mod_full$norm$x_max
    x_range <- x_max - x_min

    if (!is.numeric(x_min) ||
        !is.numeric(x_max) ||
        length(x_min) != 1 ||
        length(x_max) != 1 ||
        !is.finite(x_min) ||
        !is.finite(x_max) ||
        !is.finite(x_range) ||
        x_range <= 0) {
        stop("Invalid x range stored in mod_full$norm")
    }

    (as.numeric(x) - x_min) / x_range
}


#' Choose L from a cumulative PVE vector
choose_L_from_pve <- function(cum_pve, threshold) {
    if (is.null(cum_pve)) {
        stop("cumulated_pve not found in bayesFPCA fit")
    }

    ## Allow either 0.95/0.99 or 95/99 input.
    if (max(cum_pve, na.rm = TRUE) <= 1 && threshold > 1) {
        threshold <- threshold / 100
    }

    if (max(cum_pve, na.rm = TRUE) > 1 && threshold <= 1) {
        threshold <- threshold * 100
    }

    L <- which(cum_pve >= threshold)[1]

    if (is.na(L)) {
        L <- length(cum_pve)
    }

    L
}


find_L_from_bayesFPCA_mod <- function(mod) {
    if (!is.null(mod$list_Psi_hat)) {
        return(ncol(mod$list_Psi_hat))
    }

    if (!is.null(mod$Zeta_hat)) {
        return(ncol(mod$Zeta_hat))
    }

    if (!is.null(mod$Psi_hat)) {
        return(ncol(mod$Psi_hat))
    }

    stop("Could not infer selected L from bayesFPCA model object")
}


extract_bayesFPCA_model_choice_fit <- function(mod_mc) {
    ## This is deliberately defensive, because the model-choice object may
    ## not have exactly the same structure as run_vmp_fpca() output.

    is_fpca_fit <- function(x) {
        is.list(x) &&
            !is.null(x$time_g) &&
            (!is.null(x$mu_hat) || !is.null(x$Y_hat))
    }

    if (is_fpca_fit(mod_mc)) {
        return(mod_mc)
    }

    candidate_names <- c(
        "mod",
        "fit",
        "best_fit",
        "best_model",
        "selected_fit",
        "selected_model",
        "model"
    )

    for (nm in candidate_names) {
        if (!is.null(mod_mc[[nm]]) &&
            is_fpca_fit(mod_mc[[nm]])) {
            return(mod_mc[[nm]])
        }
    }

    stop(
        "Could not extract a fitted bayesFPCA model from ",
        "model-choice output; inspect str(mod_mc)"
    )
}


#' Fit a bayesFPCA model
#'
#' @export
fit_mod_bayesFPCA <- function(
    data,
    optns = list(
        methodChooseL = "PVE",
        PVEthreshold = 95,
        Lmax = 5,
        L = NULL,
        K = NULL,
        seed = NULL,
        lambda_L = 2
    )
) {
    if (!all(c("c", "x", "y") %in% names(data))) {
        stop("data must contain columns c, x and y")
    }

    x_min <- min(data$x)
    x_max <- max(data$x)

    if (!is.finite(x_min) ||
        !is.finite(x_max) ||
        x_max <= x_min) {
        stop("data$x must have a finite, non-zero range")
    }

    x_norm <- (data$x - x_min) / (x_max - x_min)

    time_obs <- split(x_norm, data$c)
    Y <- split(data$y, data$c)

    if (!is.null(optns$seed)) {
        set.seed(optns$seed)
    }

    methodChooseL <- optns$methodChooseL %||% "PVE"

    if (methodChooseL == "PVE") {
        Lmax <- optns$Lmax %||% 15

        ## bayesFPCA does not work with L = 1, so fit at least 2.
        Lfit <- max(Lmax, 2)

        mod <- bayesFPCA::run_vmp_fpca(
            time_obs,
            Y,
            L = Lfit,
            K = optns$K,
            verbose = FALSE,
            seed = optns$seed
        )

        L <- choose_L_from_pve(
            cum_pve = mod$cumulated_pve,
            threshold = optns$PVEthreshold %||% 95
        )

        L <- min(L, Lmax)
    } else if (methodChooseL == "fixed") {
        L <- optns$L

        if (is.null(L) ||
            length(L) != 1 ||
            is.na(L) ||
            L < 1) {
            stop(
                "optns$L must be a positive integer when ",
                "methodChooseL = 'fixed'"
            )
        }

        ## bayesFPCA does not work with L = 1, so fit at least 2.
        Lfit <- max(L, 2)

        mod <- bayesFPCA::run_vmp_fpca(
            time_obs,
            Y,
            L = Lfit,
            K = optns$K,
            verbose = FALSE,
            seed = optns$seed
        )
    } else if (methodChooseL == "model_choice") {
        Lmax <- optns$Lmax %||% 15
        lambda_L <- optns$lambda_L %||% 2

        mod_mc <- bayesFPCA::run_vmp_fpca_model_choice(
            time_obs,
            Y,
            model_choice = "L",
            list_K = list(K = optns$K),
            list_L = list(
                lambda_L = lambda_L,
                L_max = Lmax
            )
        )

        mod <- extract_bayesFPCA_model_choice_fit(mod_mc)
        L <- find_L_from_bayesFPCA_mod(mod)
    } else {
        stop(
            "methodChooseL ",
            methodChooseL,
            " not implemented"
        )
    }

    list(
        mod = mod,
        L = as.integer(L),
        norm = list(
            x_max = x_max,
            x_min = x_min
        ),
        optns = optns
    )
}


#' Construct predictions using only the first L components
#'
#' Modified from bayesFPCA:::fpc_orthgn. The observation-error
#' contribution is excluded from the variance, so intervals are for
#' the latent mean trajectory rather than for future observations.
find_Y_hat_L <- function(mod, L, level = 0.95) {
    if (!is.numeric(L) ||
        length(L) != 1 ||
        !is.finite(L) ||
        L < 1) {
        stop("L must be a positive integer")
    }

    L <- as.integer(L)

    n_available <- min(
        ncol(mod$list_Psi_hat),
        ncol(mod$Zeta_hat)
    )

    if (L > n_available) {
        stop(
            "L exceeds the number of available ",
            "bayesFPCA components"
        )
    }

    Psi_hat <- mod$list_Psi_hat[
        ,
        seq_len(L),
        drop = FALSE
    ]

    Zeta_hat <- mod$Zeta_hat[
        ,
        seq_len(L),
        drop = FALSE
    ]

    Cov_zeta_hat <- lapply(
        mod$Cov_zeta_hat,
        function(A) {
            A[
                seq_len(L),
                seq_len(L),
                drop = FALSE
            ]
        }
    )

    alpha <- (1 - level) / 2
    mu_hat <- mod$mu_hat
    N <- nrow(Zeta_hat)

    Y_hat <- vector("list", length = N)
    Y_low <- vector("list", length = N)
    Y_upp <- vector("list", length = N)

    var_names <- names(mod$Y_hat)

    if (is.null(var_names)) {
        var_names <- rownames(mod$Zeta_hat)
    }

    if (is.null(var_names)) {
        var_names <- as.character(seq_len(N))
    }

    for (i in seq_len(N)) {
        Y_hat[[i]] <- as.numeric(
            mu_hat + Psi_hat %*% Zeta_hat[i, ]
        )

        trajectory_cov <- tcrossprod(
            Psi_hat %*% Cov_zeta_hat[[i]],
            Psi_hat
        )

        sd_vec_i <- sqrt(
            pmax(diag(trajectory_cov), 0)
        )

        Y_low[[i]] <-
            Y_hat[[i]] +
            stats::qnorm(alpha) * sd_vec_i

        Y_upp[[i]] <-
            Y_hat[[i]] +
            stats::qnorm(1 - alpha) * sd_vec_i
    }

    names(Y_hat) <- var_names
    names(Y_low) <- var_names
    names(Y_upp) <- var_names

    list(
        Y_hat = Y_hat,
        Y_low = Y_low,
        Y_upp = Y_upp
    )
}


predict_interval_bayesFPCA <- function(
    Y_hat_L,
    eval_points,
    c,
    x
) {
    c <- as.character(c)

    eta_eval_points <- Y_hat_L$Y_hat[[c]]
    eta_eval_points_lower <- Y_hat_L$Y_low[[c]]
    eta_eval_points_upper <- Y_hat_L$Y_upp[[c]]

    if (is.null(eta_eval_points)) {
        stop("No bayesFPCA prediction found for cluster ", c)
    }

    eta_fun <- stats::splinefun(
        eval_points,
        eta_eval_points
    )

    lower_fun <- stats::splinefun(
        eval_points,
        eta_eval_points_lower
    )

    upper_fun <- stats::splinefun(
        eval_points,
        eta_eval_points_upper
    )

    data.frame(
        estimate = eta_fun(x),
        lower = lower_fun(x),
        upper = upper_fun(x)
    )
}


predict_eta_bayesFPCA_one_c <- function(
    Y_hat_L,
    eval_points,
    c,
    x,
    interval
) {
    c <- as.character(c)

    eta_eval_points <- Y_hat_L$Y_hat[[c]]

    if (is.null(eta_eval_points)) {
        stop("No bayesFPCA prediction found for cluster ", c)
    }

    eta_fun <- stats::splinefun(
        eval_points,
        eta_eval_points
    )

    estimate <- eta_fun(x)

    if (!interval) {
        return(estimate)
    }

    tryCatch(
        predict_interval_bayesFPCA(
            Y_hat_L = Y_hat_L,
            eval_points = eval_points,
            c = c,
            x = x
        ),
        error = function(cond) {
            warning(
                "error in finding CI for bayesFPCA: ",
                conditionMessage(cond)
            )

            data.frame(
                estimate = estimate,
                lower = NA_real_,
                upper = NA_real_
            )
        }
    )
}


#' Predict individual trajectories from a bayesFPCA fit
#'
#' @export
predict_eta_bayesFPCA <- function(
    mod_full,
    c,
    x,
    interval = FALSE,
    level = 0.95
) {
    if (length(c) != length(x)) {
        stop("c and x must have the same length")
    }

    mod <- mod_full$mod
    eval_points <- mod$time_g
    x_norm <- normalise_x_bayesFPCA(mod_full, x)

    L <- mod_full$L

    Y_hat_L <- find_Y_hat_L(
        mod = mod,
        L = L,
        level = level
    )

    c_key <- as.character(c)
    cluster_groups <- split(
        seq_along(x_norm),
        c_key
    )

    if (!interval) {
        out <- rep(NA_real_, length(x_norm))

        for (cc in names(cluster_groups)) {
            ind <- cluster_groups[[cc]]

            out[ind] <- predict_eta_bayesFPCA_one_c(
                Y_hat_L = Y_hat_L,
                eval_points = eval_points,
                c = cc,
                x = x_norm[ind],
                interval = FALSE
            )
        }

        return(out)
    }

    out <- data.frame(
        estimate = rep(NA_real_, length(x_norm)),
        lower = rep(NA_real_, length(x_norm)),
        upper = rep(NA_real_, length(x_norm))
    )

    for (cc in names(cluster_groups)) {
        ind <- cluster_groups[[cc]]

        out[ind, ] <- predict_eta_bayesFPCA_one_c(
            Y_hat_L = Y_hat_L,
            eval_points = eval_points,
            c = cc,
            x = x_norm[ind],
            interval = TRUE
        )
    }

    out
}


#' Extract an estimated eigenfunction from a bayesFPCA fit
#'
#' @export
get_efunction_bayesFPCA <- function(mod_full, i) {
    fit <- mod_full$mod

    if (!is.numeric(i) ||
        length(i) != 1 ||
        !is.finite(i) ||
        i < 1 ||
        i > ncol(fit$list_Psi_hat)) {
        stop("Requested bayesFPCA component is unavailable")
    }

    i <- as.integer(i)

    psi_fun <- stats::splinefun(
        x = fit$time_g,
        y = fit$list_Psi_hat[, i]
    )

    function(x) {
        psi_fun(
            normalise_x_bayesFPCA(
                mod_full,
                x
            )
        )
    }
}


get_c_poss_bayesFPCA <- function(mod_full) {
    ## Prefer the names used to index the fitted trajectories.
    c_poss <- names(mod_full$mod$Y_hat)

    if (is.null(c_poss)) {
        c_poss <- rownames(mod_full$mod$Zeta_hat)
    }

    if (is.null(c_poss)) {
        c_poss <- as.character(
            seq_along(mod_full$mod$Y_hat)
        )
    }

    as.character(c_poss)
}


#' Construct an empirical population GP from bayesFPCA predictions
#'
#' @export
get_GP_emp_bayesFPCA <- function(mod) {
    get_GP_emp(
        pred_fun = predict_eta_bayesFPCA,
        c_poss = get_c_poss_bayesFPCA(mod),
        mod = mod
    )
}


get_mean_bayesFPCA <- function(mod) {
    mean_fun <- stats::splinefun(
        x = mod$mod$time_g,
        y = mod$mod$mu_hat
    )

    function(x) {
        as.numeric(
            mean_fun(
                normalise_x_bayesFPCA(
                    mod,
                    x
                )
            )
        )
    }
}


#' Construct an FPC population GP from a bayesFPCA fit
#'
#' @export
get_GP_fpc_bayesFPCA <- function(mod) {
    L <- as.integer(mod$L)

    n_available <- min(
        ncol(mod$mod$list_Psi_hat),
        length(mod$mod$eigenvalues)
    )

    if (length(L) != 1 ||
        !is.finite(L) ||
        L < 1 ||
        L > n_available) {
        stop(
            "mod$L must be between 1 and the number ",
            "of available bayesFPCA components"
        )
    }

    lambda <- as.numeric(
        mod$mod$eigenvalues[seq_len(L)]
    )

    if (any(!is.finite(lambda))) {
        stop(
            "Non-finite eigenvalues found in ",
            "the bayesFPCA fit"
        )
    }

    ## Protect against tiny negative values caused by numerical error.
    lambda <- pmax(lambda, 0)

    f0 <- get_mean_bayesFPCA(mod)

    f <- function(x) {
        do.call(
            cbind,
            lapply(
                seq_len(L),
                function(k) {
                    sqrt(lambda[k]) *
                        get_efunction_bayesFPCA(
                            mod,
                            k
                        )(x)
                }
            )
        )
    }

    get_GP_fpc(
        f0 = f0,
        f = f
    )
}


#' Construct available population GP estimates from bayesFPCA
#'
#' @export
get_GP_bayesFPCA <- function(mod, x) {
    list(
        FPC = get_GP_fpc_bayesFPCA(mod)(x),
        Empirical = get_GP_emp_bayesFPCA(mod)(x)
    )
}

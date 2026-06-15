`%||%` <- function(x, y) {
    if (is.null(x)) y else x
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
        "mod", "fit", "best_fit", "best_model",
        "selected_fit", "selected_model", "model"
    )

    for (nm in candidate_names) {
        if (!is.null(mod_mc[[nm]]) && is_fpca_fit(mod_mc[[nm]])) {
            return(mod_mc[[nm]])
        }
    }

    stop("Could not extract a fitted bayesFPCA model from model-choice output; inspect str(mod_mc)")
}


#' @export
fit_mod_bayesFPCA <- function(data,
                              optns = list(methodChooseL = "PVE",
                                           PVEthreshold = 95,
                                           Lmax = 5,
                                           L = NULL,
                                           K = NULL,
                                           seed = NULL,
                                           lambda_L = 2)) {
    x_min <- min(data$x)
    x_max <- max(data$x)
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
    }

    else if (methodChooseL == "fixed") {
        L <- optns$L

        if (is.null(L) || is.na(L)) {
            stop("optns$L must be supplied and non-NA when methodChooseL = 'fixed'")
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
    }

    else if (methodChooseL == "model_choice") {
        Lmax <- optns$Lmax %||% 15
        lambda_L <- optns$lambda_L %||% 2

        mod_mc <- bayesFPCA::run_vmp_fpca_model_choice(
            time_obs,
            Y,
            model_choice = "L",
            list_K = list(K = optns$K),
            list_L = list(lambda_L = lambda_L, L_max = Lmax)
        )

        mod <- extract_bayesFPCA_model_choice_fit(mod_mc)
        L <- find_L_from_bayesFPCA_mod(mod)
    }

    else {
        stop("methodChooseL ", methodChooseL, " not implemented")
    }

    list(
        mod = mod,
        L = L,
        norm = list(x_max = x_max, x_min = x_min),
        optns = optns
    )
}


#' modified from bayesFPCA:::fpc_orthgn
#' to instead predict using only the first L PCs
#' remove contribution E_q_sigsq_eps from sd_vec_i,
#' to give CI for mean trajectory, not for observations
find_Y_hat_L <- function(mod, L, level = 0.95) {
    Psi_hat <- mod$list_Psi_hat[, 1:L, drop = FALSE]
    Zeta_hat <- mod$Zeta_hat[, 1:L, drop = FALSE]
    Cov_zeta_hat <- lapply(mod$Cov_zeta_hat, function(A){A[1:L, 1:L, drop = FALSE]})

    alpha <- (1 - level) / 2
        
    mu_hat <- mod$mu_hat
    N <- nrow(Zeta_hat)
    
    Y_hat <- Y_low <- Y_upp <- vector("list", length = N)
    var_names <- names(mod$Y_hat)
    
    for (i in 1:N) {
        Y_hat[[i]] <- as.numeric(mu_hat + Psi_hat %*% Zeta_hat[i, ])
        sd_vec_i <- sqrt(diag(tcrossprod(Psi_hat %*% 
                                         Cov_zeta_hat[[i]], Psi_hat)))
        Y_low[[i]] <- Y_hat[[i]] + qnorm(alpha) * sd_vec_i
        Y_upp[[i]] <- Y_hat[[i]] + qnorm(1 - alpha) * sd_vec_i

    }

    names(Y_hat) <- names(Y_low) <- names(Y_upp) <- var_names
    
    list(Y_hat = Y_hat, Y_low = Y_low, Y_upp = Y_upp)
}


predict_interval_bayesFPCA <- function(Y_hat_L, eval_points, c, x) {
    eta_eval_points <- Y_hat_L$Y_hat[[c]]
    eta_eval_points_lower <- Y_hat_L$Y_low[[c]]
    eta_eval_points_upper <- Y_hat_L$Y_upp[[c]]
 
    
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    estimate <- eta_fun(x)
    
    lower_fun <- stats::splinefun(eval_points, eta_eval_points_lower)
    lower <- lower_fun(x)

    upper_fun <- stats::splinefun(eval_points, eta_eval_points_upper)
    upper <- upper_fun(x)


    data.frame(estimate = estimate,
               lower = lower,
               upper = upper)
}

#' currently this does not have a level argument, level = 0.95 only
predict_eta_bayesFPCA_one_c <- function(Y_hat_L, eval_points, c, x, interval) {
    eta_eval_points <- Y_hat_L$Y_hat[[c]]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
   
    estimate <- eta_fun(x)
    if(interval)
        tryCatch(predict_interval_bayesFPCA(Y_hat_L, eval_points, c, x),
                 error = function(cond) {
                     warning("error in finding CI for bayesFPCA")
                     
                     data.frame(estimate = estimate,
                                lower = NA,
                                upper = NA)
                 })
            
    else
        return(estimate)
                           
}

#' @export
predict_eta_bayesFPCA <- function(mod_full, c, x, interval = FALSE, level = 0.95) {
    mod <- mod_full$mod
    eval_points <- mod$time_g

    norm <- mod_full$norm
    x_norm <- (x - norm$x_min) / (norm$x_max - norm$x_min)

    L <- mod_full$L
    Y_hat_L <- find_Y_hat_L(mod, L, level = level)
    

    pred_table <- tibble(x = x_norm, c = c) %>%
        group_by(c) %>%
        mutate(pred = predict_eta_bayesFPCA_one_c(Y_hat_L, eval_points, c[1], x, interval = interval))

    pred_table$pred
}

#' @export
get_efunction_bayesFPCA <- function(mod_full, i) {
    mod <- mod_full$mod
    eval_points <- mod$time_g
    norm <- mod_full$norm
    
    Psi_i <- mod$list_Psi[,i]
    
    Psi_i_fun <- splinefun(eval_points, Psi_i)
   
    efunction <- function(x) {
        x_norm <- (x - norm$x_min) / (norm$x_max - norm$x_min)
        Psi_i_fun(x_norm)
    }
    efunction
}

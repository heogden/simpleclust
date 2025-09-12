#' @export
fit_mod_bayesFPCA <- function(data,
                              optns = list(methodChooseL = "PVE",
                                           PVEthreshold = 95,
                                           Lmax = 5,
                                           K = NULL,
                                           seed = NULL)) {
    x_min <- min(data$x)
    x_max <- max(data$x)
    x_norm <- (data$x - x_min) / (x_max - x_min)
    time_obs <- split(x_norm, data$c)
    Y <- split(data$y, data$c)
    if(optns$Lmax > 1) {
        mod <- bayesFPCA::run_vmp_fpca(time_obs, Y, L = optns$Lmax, K = optns$K, verbose = FALSE, seed = optns$seed)
        
        if(optns$methodChooseL == "PVE")
            L <- sum(mod$cumulated_pve < optns$PVEthreshold) + 1
        else
            stop(paste0("methodChooseL ", optns$methodChooseL, " not yet implemented"))
    }
    else {
        ## doesn't work with L = 1, so do with L = 2 but then use only first component
        mod <- bayesFPCA::run_vmp_fpca(time_obs, Y, L = 2, K = optns$K, verbose = FALSE, seed = optns$seed)
        L <- 1
    }
    
    list(mod = mod,
         L = L,
         norm = list(x_max = x_max, x_min = x_min))
         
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

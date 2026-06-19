## fdapace can return phi, lambda and xiEst truncated to selectK components
## while xiVar retains a larger internal dimension. This causes
## fitted(..., ciOptns = ...) to fail with non-conformable matrix errors.
## Truncate xiVar to selectK so all fitted-object components are consistent.
trim_fdapace_xiVar <- function(mod) {
    K <- mod$selectK

    if (is.null(K) || length(K) != 1 || is.na(K)) {
        return(mod)
    }

    K <- as.integer(K)

    if (!is.null(mod$xiVar)) {
        mod$xiVar <- lapply(
            mod$xiVar,
            function(V) {
                if (is.null(dim(V))) {
                    return(V)
                }

                if (nrow(V) > K || ncol(V) > K) {
                    return(V[seq_len(K), seq_len(K), drop = FALSE])
                }

                V
            }
        )
    }

    mod
}


#' @export
fit_mod_fdapace <- function(data, k = NA,
                            optns = list(methodBwMu = "GCV",
                                          methodBwCov = "GCV",
                                          methodSelectK = "BIC",
                                          dataType = "Sparse")) {
    fdapace_data <- fdapace::MakeFPCAInputs(
        IDs = data$c,
        tVec = data$x,
        yVec = data$y,
        sort = TRUE,
        deduplicate = TRUE
    )

    mod <- fdapace::FPCA(
        Ly = fdapace_data$Ly,
        Lt = fdapace_data$Lt,
        optns = optns
    )

    mod <- trim_fdapace_xiVar(mod)

    mod
}

predict_interval_fdapace <- function(mod, c, x, eval_points, eta_eval_points) {
    eta_eval_points_full <- fitted(mod, ciOptns = list(alpha = 0.05))
    eta_eval_points <- eta_eval_points_full$fitted[c,]
    eta_eval_points_lower <- eta_eval_points_full$cvgLower[c,]
    eta_eval_points_upper <- eta_eval_points_full$cvgUpper[c,]
    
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


predict_eta_fdapace_one_c <- function(mod, c, x, interval) {
    eval_points <- mod$workGrid
    eta_eval_points <- fitted(mod)[c,]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
   
    estimate <- eta_fun(x)
    if(interval)
        tryCatch(
            predict_interval_fdapace(mod, c, x, eval_points, eta_eval_points),
            error = function(cond) {
                warning(
                    "error in finding CI for fdapace: ",
                    conditionMessage(cond)
                )

                data.frame(
                    estimate = estimate,
                    lower = NA_real_,
                    upper = NA_real_
                )
            }
        )
    
    else
        return(estimate)
                                      
}

#' @export
predict_eta_fdapace <- function(mod, c, x, interval = FALSE) {
    pred_table <- tibble(x = x, c = c) %>%
        group_by(c) %>%
        mutate(pred = predict_eta_fdapace_one_c(mod, c[1], x, interval))

    pred_table$pred
}



#' @export
get_efunction_fdapace <- function(mod, i) {
    x <- mod$workGrid
    delta_i <- mod$phi[, i]
    splinefun(x, delta_i)
}

#' @export
get_GP_fpc_fdapace <- function(mod) {
    K <- mod$selectK
    f0 <- function(x) {
        splinefun(mod$workGrid, mod$mu)(x)
    }
    f <- function(x) {
        sapply(1:K, function(i){ sqrt(mod$lambda[i]) * get_efunction_fdapace(mod, i)(x) })
    }
    get_GP_fpc(f0, f)
}

#' @export
get_GP_emp_fdapace <- function(mod) {
    get_GP_emp(predict_eta_fdapace, c_poss = 1:nrow(mod$xiEst), mod = mod)
}

#' @export
get_GP_direct_fdapace <- function(mod) {
    x_grid <- mod$workGrid
    m_grid <- mod$mu
    C_grid <- mod$fittedCov


    m_fun <- splinefun(x_grid, m_grid, method = "natural")
    
    function(x) {
        xo <- expand.grid(x, x)
        C_full <- akima::bicubic(x_grid, x_grid, C_grid, x0 = xo[,1],
                                 y0 = xo[,2])$z
        C <- matrix(C_full, nrow = length(x))

        list(x_poss = x,
             m = m_fun(x),
             C = C)
    }
}


#' @export
get_GP_fdapace <- function(mod, x) {
    list(FPC = get_GP_fpc_fdapace(mod)(x),
         Empirical = get_GP_emp_fdapace(mod)(x),
         Direct = get_GP_direct_fdapace(mod)(x))
}

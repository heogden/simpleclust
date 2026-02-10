#' @export
fit_mod_fdapace <- function(data, k = NA, optns = list(methodBwMu = "GCV",
                                                       methodBwCov = "GCV",
                                                       methodSelectK = "BIC",
                                                       dataType = "Sparse")) {
    fdapace_data <- fdapace::MakeFPCAInputs(IDs = data$c, tVec = data$x, yVec = data$y,
                                            sort = TRUE, deduplicate = TRUE)
    if(!is.na(k))
        optns$methodSelectK <- k
    
    fdapace::FPCA(Ly = fdapace_data$Ly, Lt = fdapace_data$Lt,
                  optns = optns)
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
        tryCatch(predict_interval_fdapace(mod, c, x, eval_points, eta_eval_points),
                 error = function(cond) {
                     warning("error in finding CI for fdapace")
                     
                     data.frame(estimate = estimate,
                                lower = NA,
                                upper = NA)
                 })
            
    else
        return(estimate)
                                      
}

#' @export
#' @param interval is a dummy here, we don't output intervals, but
#' if interval = TRUE will give in format expected for CI, with missing values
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
get_fun_fdapace <- function(mod) {
    K <- mod$selectK

    f0 <- function(x) {
        splinefun(mod$workGrid, mod$mu)(x)
    }
    f <- function(x) {
        sapply(1:K, function(i){ sqrt(mod$lambda[i]) * get_efunction_fdapace(mod, i)(x) })
    }
    list(K = K, f0 = f0, f = f)
}


#' @export
get_GP_fpc_fdapace <- function(mod) {
    fun <- get_fun_fdapace(mod)
    get_GP_fpc(fun$f0, fun$f)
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

#' @export
get_fpc_fdapace <- function(mod, x) {
    fun <- get_fun_fdapace(mod)
    list(K = fun$K,
         f0 = fun$f0(x),
         f = fun$f(x))
}


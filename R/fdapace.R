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

predict_eta_fdapace_one_c <- function(mod, c, x, interval) {
    eval_points <- mod$workGrid
    
    if(interval) {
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


        return(data.frame(estimate = estimate,
                          lower = lower,
                          upper = upper))
    }
    
    else {
        eta_eval_points <- fitted(mod)[c,]
        eta_fun <- stats::splinefun(eval_points, eta_eval_points)
        
        estimate <- eta_fun(x)
        return(estimate)
    }
    
                                      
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

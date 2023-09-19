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
    eta_eval_points <- fitted(mod)[c,]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
   
    estimate <- eta_fun(x)
    if(interval)
        return(data.frame(estimate = estimate,
                          lower = NA,
                          upper = NA))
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

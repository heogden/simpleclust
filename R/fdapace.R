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

#' @export
predict_eta_fdapace <- function(mod, c, x) {
    eval_points <- mod$workGrid
    eta_eval_points <- fitted(mod)[c,]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    eta_fun(x)   
}


#' @export
get_efunction_fdapace <- function(mod, i) {
    x <- mod$workGrid
    delta_i <- mod$phi[, i]
    splinefun(x, delta_i)
}

#' @export
fit_mod_fdapace <- function(data, k = NA, methodBwMu = "Default", methodBwCov = "Default") {
    fdapace_data <- fdapace::MakeFPCAInputs(IDs = data$c, tVec = data$x, yVec = data$y,
                                            sort = TRUE, deduplicate = TRUE)
    FVEthreshold <- ifelse(is.na(k), 0.95, 1)
    maxK <- ifelse(is.na(k), 20, k)
    fdapace::FPCA(Ly = fdapace_data$Ly, Lt = fdapace_data$Lt,
                  optns = list(FVEthreshold = FVEthreshold, maxK = maxK,
                               methodBwMu = methodBwMu, methodBwCov = methodBwCov))
}

#' @export
predict_eta_fdapace <- function(mod, c, x) {
    eval_points <- mod$workGrid
    eta_eval_points <- fitted(mod)[c,]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    eta_fun(x)   
}

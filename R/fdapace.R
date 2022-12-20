#' @export
fit_mod_fdapace <- function(data) {
    fdapace_data <- fdapace::MakeFPCAInputs(IDs = data$c, tVec = data$x, yVec = data$y,
                                            sort = TRUE, deduplicate = TRUE)
    fdapace::FPCA(Ly = fdapace_data$Ly, Lt = fdapace_data$Lt)
}

#' @export
predict_eta_fdapace <- function(mod, c, x) {
    eval_points <- mod$workGrid
    eta_eval_points <- fitted(mod)[c,]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    eta_fun(x)   
}

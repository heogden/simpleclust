find_data_gfpca <- function(data) {
    data.frame(id = as.integer(data$c), value = data$y, index = data$x)
}

#' @param method the method to use for model fitting, either "sampling" or "vb"
#' @export
fit_mod_gfpca <- function(method, data, npc, iter = 1000, warmup = 400,
                          keep_z_post = FALSE) {
    data_gfpca <- find_data_gfpca(data)
    mod <- gfpca2::gfpca_Bayes(data = data_gfpca, npc = npc, family = "normal",
                               method = method, iter = iter, warmup = warmup)
    if(keep_z_post) {
        result <- mod
    } else {
        result <- mod[names(mod) != "z.post"]
    }
    result
}

#' @export
predict_eta_gfpca <- function(mod, c, x) {
    eval_points <- mod$Yhat$index[mod$Yhat$id==c]
    eta_eval_points <- mod$Yhat$value[mod$Yhat$id==c]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    eta_fun(x)
}

#' @export
predict_eta_lower_gfpca <- function(mod, c, x) {
    eval_points <- mod$Yhat$index[mod$Yhat$id==c]
    eta_eval_points <- mod$Yhat$lower[mod$Yhat$id==c]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    eta_fun(x)
}

#' @export
predict_eta_upper_gfpca <- function(mod, c, x) {
    eval_points <- mod$Yhat$index[mod$Yhat$id==c]
    eta_eval_points <- mod$Yhat$upper[mod$Yhat$id==c]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    eta_fun(x)
}

delta_i_gfpca <- function(i, x, mod) {
    efunctions <- mod$efunctions
    if(!is.matrix(efunctions))
        efunctions <- matrix(efunctions, ncol = 1)
    x_grid <- mod$index
    delta_i_unnorm_x <- efunctions[,i]
    delta_i_unnorm <- splinefun(x_grid, delta_i_unnorm_x)
    const_delta_i <- sqrt(integrate(function(t){delta_i_unnorm(t)^2}, 0, 1)$value)
    delta_i_unnorm(x) / const_delta_i
}

#' @export
delta_hat_gfpca <- function(x, mod) {
    Reduce(cbind, lapply(1:mod$npc, delta_i_gfpca, x = x, mod = mod))
}


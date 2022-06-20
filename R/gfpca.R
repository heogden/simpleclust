find_data_gfpca <- function(data) {
    data.frame(id = as.integer(data$c), value = data$y, index = data$x)
}

#' @param method the method to use for model fitting, either "sampling" or "vb"
#' @export
fit_mod_gfpca <- function(method, data, npc, iter = 1000, warmup = 400) {
    data_gfpca <- find_data_gfpca(data)
    gfpca2::gfpca_Bayes(data = data_gfpca, npc = npc, family = "normal",
                        method = method, iter = iter, warmup = warmup)
}

#' @export
predict_eta_gfpca <- function(mod, c, x) {
    eval_points <- mod$Yhat$index[mod$Yhat$id==c]
    eta_eval_points <- mod$Yhat$value[mod$Yhat$id==c]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    eta_fun(x)
}

#' @export
fit_mod_gamcat <- function(data, k = NA) {
    if(is.na(k))
        k <- 5 # really specifies k_max here
    gamcat:::fit_no_var_pen(data, nbasis = 10, family = "gaussian", k_max = k)
}

#' @export
predict_eta_gamcat <- function(mod, c, x) {
    gamcat:::predict_gamcat(mod, newdata = list(c = c, x = x))
}

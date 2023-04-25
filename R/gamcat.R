#' @export
fit_mod_gamcat <- function(data, k) {
    gamcat:::fit_given_k(k, data)
}

#' @export
predict_eta_gamcat <- function(mod, c, x) {
    gamcat:::predict_gamcat(mod, newdata = list(c = c, x = x))
}


#' @export
get_efunction_gamcat <- function(mod, i) {
    function(x) {
        mod$delta(x)[,i]
    }
    
}

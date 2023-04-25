#' @export
fit_mod_flexl <- function(data, sp, k, nbasis = 10) {
    flexl:::fit_given_sp(data, sp, k, nbasis)
}

#' @export
predict_eta_flexl <- function(mod, c, x) {
    flexl:::predict_flexl(mod, newdata = list(c = c, x = x))
}


#' @export
get_efunction_flexl <- function(mod, i) {
    function(x) {
        mod$delta(x)[,i]
    }
    
}

#' @export
fit_mod_flexl <- function(data, nbasis = 10) {
    flexl:::fit_flexl(data, nbasis)
}

#' @export
predict_eta_flexl <- function(mod, c, x) {
    flexl:::predict_flexl(mod, newdata = list(c = c, x = x))
}


#' @export
#' #' this is not normalised
get_efunction_flexl <- function(mod, i) {
    function(x) {
        mod$f(x)[,i]
    }
    
}

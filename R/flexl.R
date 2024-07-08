#' @export
fit_mod_flexl <- function(data, nbasis = 10) {
    flexl:::fit_flexl(data, nbasis)
}

#' @export
predict_eta_flexl <- function(mod, c, x, interval = FALSE,
                              level = 0.95, samples = NULL,
                              n_samples = 1000) {
    flexl:::predict_flexl(mod, newdata = list(c = c, x = x),
                          interval = interval, level = level,
                          samples = samples, n_samples = n_samples)
}


#' this is not normalised
#' @export
get_efunction_flexl <- function(mod, i) {
    function(x) {
        mod$f(x)[,i]
    }
    
}


#' @export
get_GP_flexl <- function(mod) {
    get_GP_fpc(mod$f0, mod$f)
}

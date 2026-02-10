#' @export
fit_mod_adastrumm <- function(data, nbasis = 10) {
    adastrumm:::fit_adastrumm(data, nbasis)
}

#' @export
predict_eta_adastrumm <- function(mod, c, x, interval = FALSE,
                              level = 0.95, samples = NULL,
                              n_samples = 1000) {
    adastrumm:::predict_adastrumm(mod, newdata = list(c = c, x = x),
                          interval = interval, level = level,
                          samples = samples, n_samples = n_samples)
}


#' this is not normalised
#' @export
get_efunction_adastrumm <- function(mod, i) {
    function(x) {
        mod$f(x)[,i]
    }
    
}


#' @export
get_fun_adastrumm <- function(mod) {
    norm <- mod$norm
    f0<- function(x) {
        x_star <- (x - norm$m_x) / norm$s_x 
        y_star <- mod$f0(x_star)
        norm$m_y + norm$s_y * y_star
    }
    f <- function(x) {
        x_star <- (x - norm$m_x) / norm$s_x 
        norm$s_y *  mod$f(x_star)
    }
    list(K = mod$k, f0 = f0, f = f)
}


#' @export
get_GP_fpc_adastrumm <- function(mod) {
    fun <- get_fun_adastrumm(mod)
    get_GP_fpc(fun$f0, fun$f)

}

#' @export
get_GP_emp_adastrumm <- function(mod) {
    get_GP_emp(predict_eta_adastrumm, c_poss = unique(mod$data$c), mod = mod)
}

#' @export
get_GP_adastrumm <- function(mod, x) {
    list(FPC = get_GP_fpc_adastrumm(mod)(x),
         Empirical = get_GP_emp_adastrumm(mod)(x))
}

#' @export
get_fpc_adastrumm <- function(mod, x) {
    fun <- get_fun_adastrumm(mod)
    list(K = fun$K,
         f0 = fun$f0(x),
         f = fun$f(x))
}

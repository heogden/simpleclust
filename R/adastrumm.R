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
get_GP_fpc_adastrumm <- function(mod) {
    norm <- mod$norm
    m <- function(x) {
        x_star <- (x - norm$m_x) / norm$s_x 
        y_star <- mod$f0(x_star)
        norm$m_y + norm$s_y * y_star
    }
    f <- function(x) {
        x_star <- (x - norm$m_x) / norm$s_x 
        norm$s_y *  mod$f(x_star)
    }
    get_GP_fpc(m, f)
}

#' @export
get_GP_emp_adastrumm <- function(mod) {
    get_GP_emp(predict_eta_adastrumm, c_poss = unique(mod$data$c), mod = mod)
}

#' @export
get_GP_emp_correction_adastrumm <- function(mod) {
    u_hat <- mod$u_hat
    u_hat_outer <- matrix(apply(u_hat, 1, tcrossprod), nrow = mod$k^2)
    V_hat <- matrix(rowMeans(u_hat_outer),
                    nrow = mod$k, ncol = mod$k)
    D_hat <- diag(1, nrow = mod$k, ncol = mod$k) - V_hat
    norm <- mod$norm
    correction <- function(x) {
        x_star <- (x - norm$m_x) / norm$s_x 
        F <- norm$s_y *  mod$f(x_star)
        F %*% D_hat %*% t(F)
    }
    correction
}

#' @export
get_GP_adastrumm <- function(mod, x) {
    GP_emp <- get_GP_emp_adastrumm(mod)(x)
    
    correction <- get_GP_emp_correction_adastrumm(mod)(x)
    GP_emp_corrected <- GP_emp
    GP_emp_corrected$C <- GP_emp$C + correction
    
    list(FPC = get_GP_fpc_adastrumm(mod)(x),
         Empirical = GP_emp,
         EmpiricalCorrected = GP_emp_corrected)
}


#' @export
fit_mod_mgcv <- function(data, nbasis  = 10, bam = FALSE, discrete = FALSE) {
    if(bam) 
        mgcv::bam(y ~ s(x, k = nbasis, m = 2) +
                      s(x, as.factor(c), k = nbasis, bs = "fs", m = 2),
                  data = data, discrete = discrete)
    else
         mgcv::gam(y ~ s(x, k = nbasis, m = 2) +
                      s(x, as.factor(c), k = nbasis, bs = "fs", m = 2),
                   data = data, method = "REML")
    
}

#' @export
fit_mod_gamm <- function(data, nbasis = 10, random_slope = FALSE) {
    data$c <- as.factor(data$c)
    if(random_slope)
        mgcv::bam(y ~ s(x, k = nbasis) + s(c, bs = "re") + s(c, x, bs = "re"), data = data)
    else
        mgcv::bam(y ~ s(x, k = nbasis) + s(c, bs = "re"), data = data)
}


#' @export
predict_eta_mgcv <- function(mod, c, x, interval = FALSE,
                             level = 0.95, samples = NULL,
                             n_samples = 1000) {
    pred <- mgcv:::predict.gam(mod, newdata = list(c = c, x = x), se.fit = interval)
    if(interval) {
        alpha <- (1-level)/2
        h <- qnorm(1-alpha)
        return(data.frame(estimate = pred$fit,
                          lower = pred$fit - h * pred$se.fit,
                          upper = pred$fit + h * pred$se.fit))
    }
    else {
        return(pred)
    }
    
}

#' @export
get_GP_mgcv <- function(mod) {
    c_poss <- levels(mod$model$"as.factor(c)")
    get_GP_emp(predict_eta_mgcv, c_poss)
}

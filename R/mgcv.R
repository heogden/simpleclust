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
    function(x) {
        #' predict for this x, for every cluster c
        x_pred <- expand.grid(x = x, c = c_poss)
        pred <- mgcv:::predict.gam(mod, newdata = x_pred)
        #' put into matrix form, one column per cluster c
        pred_mat <- matrix(pred, nrow = length(x))
        m <- rowMeans(pred_mat)

        resid_mat <- pred_mat - m

        outer_resids <- apply(resid_mat, 2, function(x){outer(x, x)})
        C <- matrix(rowMeans(outer_resids), nrow = length(x), ncol = length(x))
        list(m = m, C = C)
    }
}

#' @export
fit_mod_sitar <- function(data, nbasis) {
    sitar::sitar(x = x, y = y, id = c, data = data, df = nbasis)
}

#' @export
predict_eta_sitar <- function(mod, c, x, interval = FALSE, level = 0.95) {
    est <- as.numeric(predict(mod, newdata = data.frame(c = c, x = x)))
    if(interval) {
        return(data.frame(estimate = est,
                          lower = NA,
                          upper = NA))
        
    } else {
        return(est)
    }
    
}



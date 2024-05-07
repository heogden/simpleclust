#' @export
fit_mod_lmer <- function(data, random_slope = FALSE) {
    if(random_slope) {
        form <- formula(y ~ x + (1 + x | c))
    } else {
        form <- formula(y ~ x + (1 | c))
    }
    
   
    lme4::lmer(form, data, control = lme4::lmerControl(check.nobs.vs.nRE = "warning"))
}

#' @export
predict_eta_lmer <- function(mod, c, x, interval = FALSE, level = 0.95, n_samples = 1000) {
    est <- as.numeric(lme4:::predict.merMod(mod, newdata = data.frame(c = c, x = x)))
    
    if(interval) {
        ## This seems to ocassionally crash R, so switching off for now
        ## Treat interval as a dummy variable for now
        ## result <- merTools:::predictInterval(merMod = mod, newdata = data.frame(c = c, x = x),
        ##                                      level = 0.95, n.sims = n_samples,
        ##                                      stat = "mean", type = "linear.prediction",
        ##                                      include.resid.var = FALSE)
        ## return(data.frame(estimate = est,
        ##                   lower = result$lwr,
        ##                   upper = result$upr))
        return(data.frame(estimate = est,
                          lower = NA,
                          upper = NA))
        
    } else {
        return(est)
    }
}

find_y_refund <- function(ydata) {
    t <- sort(unique(ydata$.index))
    n <- max(ydata$.obs)
    T_tot <- length(t)
    y_refund <- matrix(nrow = n, ncol = T_tot)

    t_index_ydata <- sapply(ydata$.index, function(ti){which(t == ti)})
    
    for(j in seq_along(ydata$.obs)) {
        y_refund[ydata$.obs[j], t_index_ydata[j]] <- ydata$.value[j]
    }
    y_refund
}

find_data_refund <- function(data) {
    ydata <- data.frame(.obs = as.integer(data$c), .index = data$x, .value = data$y)
    t <- sort(unique(ydata$.index))
    n <- max(ydata$.obs)

    data <- data.frame(y = I(find_y_refund(ydata)),
                       c = factor(1:n))
    list(data = data, ydata = ydata, t = t)
}



#' @param method the method to use for model fitting, either "spline" or "fpca"
#' @export
fit_mod_refund <- function(method, data, k = NA) {
    data_refund <- find_data_refund(data)
    t <- data_refund$t

    frm <- switch(method, 
                  "spline" = formula(y ~ s(c, bs = "re")),
                  "fpca" = formula(y ~ pcre(id = c, efunctions = ef, evalues = ev, yind = t)),
                  "method not recognised")
    
    if(method == "fpca") {
        mod_mean_only <- refund::pffr(y ~ 1, yind = t, data = data_refund$data, ydata = data_refund$ydata)

        resid <- resid(mod_mean_only)
        colnames(resid)[1] <- ".id"
        if(is.na(k)) {
            fpce <- refund::fpca.sc(ydata = resid, pve=.95, nbasis=20)
        } else {
            k <- as.integer(k)
            fpce <- refund::fpca.sc(ydata = resid, npc = k, nbasis = 20)
        }
        
        
        ef <- fpce$efunctions
        ev <- fpce$evalues
    }

    k_yindex <- ifelse(is.na(k), 5, k)
    mod <- refund::pffr(frm, yind = t, data = data_refund$data, ydata = data_refund$ydata,
                        bs.yindex = list(bs = "ps", k = k_yindex, m = c(2, 1)))
    if(method == "fpca") 
        mod_ext <- list(mod = mod, ef = ef)
    else
        mod_ext <- list(mod = mod)
    mod_ext
}

predict_eta_refund_one_c <- function(mod, c, x) {
    eval_points <- mod$mod$pffr$yind
    eta_eval_points <- predict(mod$mod, newdata = data.frame(c = as.integer(c)))
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    eta_fun(x)     
}

#' @export
predict_eta_refund <- function(mod, c, x) {
    pred_table <- tibble(x = x, c = c) %>%
        group_by(c) %>%
        mutate(pred = predict_eta_refund_one_c(mod, c[1], x))

    pred_table$pred
}


delta_i_fpca <- function(i, x, mod) {
    x_grid <- mod$mod$pffr$pcreterms$"pcre(id = c, efunctions = ef, evalues = ev, yind = t)"$yind
    ef <- mod$ef
    splinefun(x_grid, ef[,i])(x)
}

#' @export
delta_hat_fpca <- function(x, mod) {
    k <- ncol(mod$ef)
    Reduce(cbind, lapply(1:k, delta_i_fpca, x = x, mod = mod))
}


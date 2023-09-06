find_Y_refund <- function(ydata) {
    t <- sort(unique(ydata$.index))
    n <- max(ydata$.id)
    T_tot <- length(t)
    Y <- matrix(nrow = n, ncol = T_tot)

    t_index_ydata <- sapply(ydata$.index, function(ti){which(t == ti)})
    
    for(j in seq_along(ydata$.id)) {
        Y[ydata$.id[j], t_index_ydata[j]] <- ydata$.value[j]
    }
    Y
}

find_ydata_refund <- function(data) {
    data.frame(.id = as.integer(data$c), .index = data$x, .value = data$y)
}



#' @export
fit_mod_refund <- function(data, method = "fpca.sc", k = NULL, pve = .99, nbasis = 10,
                           n.boot = 100) {
    ydata <- find_ydata_refund(data)
    if(method == "ccb.fpc") {
        Y <- find_Y_refund(ydata)
    }
    
    result <- switch(method,
                     fpca.sc = refund::fpca.sc(ydata = ydata, nbasis = nbasis, pve = pve, npc = k),
                     ccb.fpc = refund::ccb.fpc(Y = Y, nbasis = nbasis, pve = pve, n.boot = n.boot),
                     stop("method", method, "not found"))

    if(method == "ccb.fpc")
        result$argvals <- sort(unique(ydata$.index))

    
    result

}

predict_eta_refund_one_c <- function(mod, c, x) {
    eval_points <- mod$argvals
    eta_eval_points <- mod$Yhat[c,]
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

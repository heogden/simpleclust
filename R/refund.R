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
fit_mod_refund <- function(data, method = "fpca.sc", k = NA, pve = .99, nbasis = 10,
                           var = TRUE, n.boot = 100) {
    ydata <- find_ydata_refund(data)

    has_fixed_k <- !is.null(k) && length(k) == 1 && !is.na(k)

    if (method == "fpca.sc") {
        return(
            refund::fpca.sc(
                ydata = ydata,
                nbasis = nbasis,
                pve = pve,
                npc = if (has_fixed_k) k else NULL,
                var = var
            )
        )
    }

    if (method == "ccb.fpc") {
        if (has_fixed_k) {
            stop("Goldsmith-Oracle is not available: refund::ccb.fpc() does not support fixed npc/K")
        }

        Y <- find_Y_refund(ydata)

        result <- refund::ccb.fpc(
            Y = Y,
            nbasis = nbasis,
            pve = pve,
            n.boot = n.boot
        )

        result$argvals <- sort(unique(ydata$.index))

        return(result)
    }

    stop("method ", method, " not found")
}

predict_eta_refund_one_c <- function(mod, c, x, interval, level) {
    eval_points <- mod$argvals
    eta_eval_points <- mod$Yhat[c,]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    estimate <- eta_fun(x)
    if(interval) {
        q <- qnorm(1 - (1 - level)/2)
        sd_eval_points <- sqrt(mod$diag.var[c,])
        sd_fun <- stats::splinefun(eval_points, sd_eval_points)
        upper <- estimate + q * sd_fun(x)
        lower <- estimate - q * sd_fun(x)
        return(data.frame(estimate = estimate,
                          lower = lower,
                          upper = upper))
    } else {
        return(estimate)
    }    
}

#' @export
predict_eta_refund <- function(mod, c, x, interval = FALSE, level = 0.95) {
    pred_table <- tibble(x = x, c = c) %>%
        group_by(c) %>%
        mutate(pred = predict_eta_refund_one_c(mod, c[1], x, interval = interval, level = level))

    pred_table$pred
}

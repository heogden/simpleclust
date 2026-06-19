#' Fit a separate local GAM to each cluster
#'
#' This is a fully local baseline: no information is shared between clusters.
#' A separate GAM with the same type of spline basis is fitted to each cluster.
#'
#' @export
fit_mod_local_gam <- function(data, k = 10, bs = "cr", method = "REML") {
    dat_list <- split(data, data$c)

    mods <- lapply(
        dat_list,
        fit_local_gam_one_c,
        k = k,
        bs = bs,
        method = method
    )

    structure(
        list(
            mods = mods,
            data = data,
            k = k,
            bs = bs,
            method = method
        ),
        class = "local_gam"
    )
}


fit_local_gam_one_c <- function(data_c, k = 10, bs = "cr", method = "REML") {
    n_unique <- length(unique(data_c$x))

    ## Keep the same spline basis type in all cases, but do not request more
    ## basis functions than can be supported by the local data.
    k_use <- min(k, n_unique)

    mgcv::gam(
        y ~ s(x, k = k_use, bs = bs),
        data = data_c,
        method = method
    )
}


#' Predict individual trajectories from separate local GAMs
#'
#' Confidence intervals are approximate pointwise intervals for the fitted
#' mean trajectory. They do not share information between clusters.
#'
#' @export
predict_eta_local_gam <- function(mod, c, x, interval = FALSE,
                                  level = 0.95, unconditional = TRUE) {
    if (length(c) != length(x)) {
        stop("c and x must have the same length")
    }

    ind_by_c <- split(seq_along(x), c)

    if (!interval) {
        out <- rep(NA_real_, length(x))

        for (cc in names(ind_by_c)) {
            ind <- ind_by_c[[cc]]
            fit <- mod$mods[[as.character(cc)]]

            if (is.null(fit)) {
                warning("No local GAM found for cluster ", cc)
                next
            }

            out[ind] <- as.numeric(
                stats::predict(
                    fit,
                    newdata = data.frame(x = x[ind]),
                    se.fit = FALSE
                )
            )
        }

        return(out)
    }

    out <- data.frame(
        estimate = rep(NA_real_, length(x)),
        lower = rep(NA_real_, length(x)),
        upper = rep(NA_real_, length(x))
    )

    q <- stats::qnorm((1 + level) / 2)

    for (cc in names(ind_by_c)) {
        ind <- ind_by_c[[cc]]
        fit <- mod$mods[[as.character(cc)]]

        if (is.null(fit)) {
            warning("No local GAM found for cluster ", cc)
            next
        }

        pred <- stats::predict(
            fit,
            newdata = data.frame(x = x[ind]),
            se.fit = TRUE,
            unconditional = unconditional
        )

        estimate <- as.numeric(pred$fit)
        se <- as.numeric(pred$se.fit)

        out[ind, ] <- data.frame(
            estimate = estimate,
            lower = estimate - q * se,
            upper = estimate + q * se
        )
    }

    out
}

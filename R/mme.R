fit_mod_mm <- function(subject, data, start) {
    cat("subject = ", subject, "\n")
    data_subject <- dplyr::filter(data, c == subject)
    mod <- NULL
    try(mod <- nls(y ~ (c1 + (a1 * x)/(b1 + x)), data = data_subject, start = list(a1 = 5, b1 = 20, c1 = 2.5), trace = FALSE))
    mod
}

#' start: default is same as used by Walters2024 for weights
#' for heights, use c(a1 = 60, b1 = 530, c1 = 50) instead
#' @export
fit_mod_mme <- function(data, start = list(a1 = 5, b1 = 20, c1 = 2.5)) {
    subjects <- unique(data$c)
    lapply(subjects, fit_mod_mm, data = data, start = start)
}

predict_eta_mme_one_c <- function(mod, c, x, interval) {
    mod_c <- mod[[c]]
    if(length(mod_c) > 0) {
        est <- predict(mod[[c]], newdata = list(x = x))
    } else {
        est <- rep(NA, length(x))
    }
    if(interval) {
        return(data.frame(estimate = est,
                          lower = NA,
                          upper = NA))
        
    } else {
        return(est)
    }
}

#'@export
predict_eta_mme <- function(mod, c, x, interval = FALSE, level = 0.95) {
    pred_table <- tibble(x = x, c = c) %>%
        group_by(c) %>%
        mutate(pred = predict_eta_mme_one_c(mod, c[1], x, interval))

    pred_table$pred
}


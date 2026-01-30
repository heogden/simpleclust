#' knots = 7, p = 3 should give knots + p = 10 basis functions
#' @export
fit_mod_face <- function(data, knots = 7, p = 3, m = 2, pve = 0.99) {
    data_face <- data %>%
        rename(subj = c,
               argvals = x)

    mod <- face::face.sparse(data_face, knots = knots, p = p, m = m, pve = pve)
    list(mod = mod, data = data)
}

predict_eta_face_one_c <- function(mod_full, c, x, interval, level) {
    mod <- mod_full$mod
    data <- mod_full$data

    l <- length(x)

    data_c <- data %>% filter(c == !!c)
    newdata_and_data_c <- data.frame(argvals = c(x, data_c$x),
                                     subj = c,
                                     y = c(rep(NA, l), data_c$y))
    est_full <- predict(mod, newdata = newdata_and_data_c)

    estimate <- est_full$y.pred[1:l]
    if(interval) {
        se <- est_full$se.pred[1:l]
        q <- qnorm(1 - (1 - level)/2)
        upper <- estimate + q * se
        lower <- estimate - q * se
        return(data.frame(estimate = estimate,
                          lower = lower,
                          upper = upper))
    } else {
        return(estimate)
    }
}

#'@export
predict_eta_face <- function(mod, c, x, interval = FALSE, level = 0.95) {
    pred_table <- tibble(x = x, c = c) %>%
        group_by(c) %>%
        mutate(pred = predict_eta_face_one_c(mod, c[1], x, interval, level))

    pred_table$pred
}

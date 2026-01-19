#' @export
fit_mod_hbgd <- function(data, method, ...) {
    data_hbgd <- data %>%
        rename(subjid = c,
               agedays = x,
               htcm = y) %>%
        mutate(sex = "Female") #' dummy, needed for fitting
    mod <- hbgd::get_fit(data_hbgd, method = method, ...)
    list(mod = mod,
         data = data_hbgd)
}

predict_eta_hbgd_one_c <- function(mod, c, x, interval) {
    est <- hbgd::fit_trajectory(subset(mod$data, subjid == c),
                                mod$mod,
                                xg = x)$fitgrid$y
    if(interval) {
        return(data.frame(estimate = est,
                          lower = NA,
                          upper = NA))
        
    } else {
        return(est)
    }
}

#'@export
predict_eta_hbgd <- function(mod, c, x, interval) {
    pred_table <- tibble(x = x, c = c) %>%
        group_by(c) %>%
        mutate(pred = predict_eta_hbgd_one_c(mod, c[1], x, interval))

    pred_table$pred
}

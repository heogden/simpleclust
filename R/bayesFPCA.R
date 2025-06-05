#' TODO: still need to check if the code below will
#' work if the time domain is not [0, 1]
#' May need to standardise first.

#' @export
fit_mod_bayesFPCA <- function(data,
                              optns = list(methodChooseK = "PVE",
                                           PVEthreshold = 95)) {
    x_min <- min(data$x)
    x_max <- max(data$x)
    x_norm <- (data$x - x_min) / (x_max - x_min)
    time_obs <- split(x_norm, data$c)
    Y <- split(data$y, data$c)
    list(mod = bayesFPCA::run_vmp_fpca(time_obs, Y, L = 5, verbose = FALSE),
         norm = list(x_max = x_max, x_min = x_min))
         
}

predict_interval_bayesFPCA <- function(mod, c, x) {
    eval_points <- mod$time_g

    eta_eval_points <- mod$Y_hat[[c]]
    eta_eval_points_lower <- mod$Y_low[[c]]
    eta_eval_points_upper <- mod$Y_upp[[c]]
    
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
    estimate <- eta_fun(x)
    
    lower_fun <- stats::splinefun(eval_points, eta_eval_points_lower)
    lower <- lower_fun(x)

    upper_fun <- stats::splinefun(eval_points, eta_eval_points_upper)
    upper <- upper_fun(x)


    data.frame(estimate = estimate,
               lower = lower,
               upper = upper)
}

#' currently this does not have a level argument, level = 0.95 only
predict_eta_bayesFPCA_one_c <- function(mod, c, x, interval) {
    eval_points <- mod$time_g
    eta_eval_points <- mod$Y_hat[[c]]
    eta_fun <- stats::splinefun(eval_points, eta_eval_points)
   
    estimate <- eta_fun(x)
    if(interval)
        tryCatch(predict_interval_bayesFPCA(mod, c, x),
                 error = function(cond) {
                     warning("error in finding CI for bayesFPCA")
                     
                     data.frame(estimate = estimate,
                                lower = NA,
                                upper = NA)
                 })
            
    else
        return(estimate)
                           
}

#' @export
predict_eta_bayesFPCA <- function(mod_full, c, x, interval = FALSE) {
    mod <- mod_full$mod
    norm <- mod_full$norm
    x_norm <- (x - norm$x_min) / (norm$x_max - norm$x_min)

    pred_table <- tibble(x = x_norm, c = c) %>%
        group_by(c) %>%
        mutate(pred = predict_eta_bayesFPCA_one_c(mod, c[1], x, interval = interval))

    pred_table$pred
}

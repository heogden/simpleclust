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


#' @export
get_efunction_face <- function(mod, i) {
    x <- mod$mod$argvals.new
    delta_i <- mod$mod$eigenfunctions[, i]
    splinefun(x, delta_i)
}

#' @export
get_fun_face <- function(mod) {
    K <- mod$mod$npc
    f0 <- function(x) {
        splinefun(mod$mod$argvals.new, mod$mod$mu.new)(x)
    }
    f <- function(x) {
        sapply(1:K, function(i){ sqrt(mod$mod$eigenvalues[i]) * get_efunction_face(mod, i)(x) })
    }
    list(K = K, f0 = f0, f = f)
}


#' @export
get_GP_fpc_face <- function(mod) {
    fun <- get_fun_face(mod)
    get_GP_fpc(fun$f0, fun$f)
}

#' @export
get_GP_emp_face <- function(mod) {
    n_c <- length(unique(mod$data$c))
    get_GP_emp(predict_eta_face, c_poss = 1:n_c, mod = mod)
}

#' @export
get_GP_direct_face <- function(mod) {
    x_grid <- mod$mod$argvals.new
    m_grid <- mod$mod$mu.new
    C_grid <- mod$mod$Chat.new


    m_fun <- splinefun(x_grid, m_grid, method = "natural")
    
    function(x) {
        xo <- expand.grid(x, x)
        C_full <- akima::bicubic(x_grid, x_grid, C_grid, x0 = xo[,1],
                                 y0 = xo[,2])$z
        C <- matrix(C_full, nrow = length(x))

        list(x_poss = x,
             m = m_fun(x),
             C = C)
    }
}


#' @export
get_GP_face <- function(mod, x) {
    list(FPC = get_GP_fpc_face(mod)(x),
         Empirical = get_GP_emp_face(mod)(x),
         Direct = get_GP_direct_face(mod)(x))
}

#' @export
get_fpc_face <- function(mod, x) {
    fun <- get_fun_face(mod)
    list(K = fun$K,
         f0 = fun$f0(x),
         f = fun$f(x))
}

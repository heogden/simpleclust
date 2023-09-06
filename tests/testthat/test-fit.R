test_that("fitting works with different methods", {
    library(tidyverse)
    
    sigma_u <- 0.5
    sigma <- 0.1
    n_clusters <- 50
    n_obs_per_cluster <- 10
    beta_0 <- -1
    beta_1 <- 2

    set.seed(1)

    u <- rnorm(n_clusters, sd = sigma_u)

    x_full <- seq(0, 1, length.out = 1000)
    x_index <- sample(seq_along(x_full), n_clusters * n_obs_per_cluster, replace = TRUE)

    data <- bind_cols(x_index = x_index,
                      c = rep(1:n_clusters, each = n_obs_per_cluster)) %>%
        mutate(x = x_full[x_index],
               eta = (beta_0 + beta_1 * x + u[c]),
               epsilon = rnorm(length(x_index), 0, sigma),
               y = eta + epsilon)

    eta_data <- crossing(x = x_full,
                         c = 1:n_clusters) %>%
        mutate(eta = (beta_0 + beta_1 * x + u[c]))

    system.time(mod_fdapace <- fit_mod_fdapace(data))
    
    system.time(mod_refund <- fit_mod_refund(data))
    system.time(mod_refund_ccb <- fit_mod_refund(data, "ccb.fpc", n.boot = 25))

    system.time(mod_flexl <- fit_mod_flexl(data))

    pred_data <- eta_data %>%
        mutate(eta_hat_fdapace = predict_eta_fdapace(mod_fdapace, c, x),
               eta_hat_refund = predict_eta_refund(mod_refund, c, x),
               eta_hat_refund_ccb = predict_eta_refund(mod_refund_ccb, c, x),
               eta_hat_flexl = predict_eta_flexl(mod_flexl, c, x))

    
    pred_data_l <- pred_data %>%
        pivot_longer(starts_with("eta_hat"), names_to = "method", names_prefix = "eta_hat_", values_to = "eta_hat")

    pred_data_l %>%
        filter(c <= 20) %>%
        ggplot(aes(x = x, y = eta_hat)) +
        geom_line(aes(colour = method)) +
        geom_line(aes(y = eta), linetype = "dashed") +
        geom_point(aes(x = x, y = y), data = data %>% filter(c <= 20)) +
        facet_wrap(~c)

    pred_data_l %>%
        mutate(SE = (eta_hat - eta)^2) %>%
        group_by(method) %>%
        summarise(MSE = mean(SE))
    #' fdapace does slighly better than refund here
    #' flexl does better than either other approach

    #' check estimated eigenfunctions
    curve(-get_efunction_fdapace(mod_fdapace, 1)(x), from = 0, to = 1)
    curve(get_efunction_flexl(mod_flexl, 1)(x)/0.408, add = TRUE, col = 3)
    abline(h = 1, lty = 2)

    #' RSS
    data %>%
        mutate(eta_hat_fdapace = predict_eta_fdapace(mod_fdapace, c, x),
               eta_hat_refund = predict_eta_refund(mod_refund, c, x),
               eta_hat_refund_ccb = predict_eta_refund(mod_refund_ccb, c, x),
               eta_hat_flexl = predict_eta_flexl(mod_flexl, c, x)) %>%
        mutate(ss_fdapace = (y - eta_hat_fdapace)^2,
               ss_refund = (y - eta_hat_refund)^2,
               ss_refund_ccb = (y - eta_hat_refund_ccb)^2,
               ss_flexl = (y - eta_hat_flexl)^2,
               ss_true = (y - eta)^2) %>%
        summarise(rss_fdapace = sum(ss_fdapace),
                  rss_refund = sum(ss_refund),
                  rss_refund_ccb = sum(ss_refund_ccb),
                  rss_flexl = sum(ss_flexl),
                  rss_true = sum(ss_true))
    #' fdapace has higher RSS than truth!
    #' refund_ccb has the lowest RSS: looks like it is overfitting
        
    
})

test_that("spline fitting works with a small number of obs per cluster", {
    sigma_u <- 0.5
    sigma <- 0.1
    n_clusters <- 50
    n_obs_per_cluster <- 5
    beta_0 <- -1
    beta_1 <- 2

    set.seed(1)

    u <- rnorm(n_clusters, sd = sigma_u)

    x_full <- seq(0, 1, length.out = 1000)
    x_index <- sample(seq_along(x_full), n_clusters * n_obs_per_cluster, replace = TRUE)

    data <- bind_cols(x_index = x_index,
                      c = rep(1:n_clusters, each = n_obs_per_cluster)) %>%
        mutate(x = x_full[x_index],
               eta = (beta_0 + beta_1 * x + u[c]),
               epsilon = rnorm(length(x_index), 0, sigma),
               y = eta + epsilon)

    expect_error(fit_mod_refund("spline", data, k = 5))
    mod_refund <- fit_mod_refund("spline", data, k = 4)
    
})

test_that("can add CI to predictions in some cases", {
    #' modified from refund::ccb.fpc
    data(cd4)
    #' obtain a subsample of the data with 25 subjects
    set.seed(1236)
    sample = sample(1:dim(cd4)[1], 25)
    Y.sub = cd4[sample,]
    
    #' obtain a mixed-model based FPCA decomposition
    Fit.MM = fpca.sc(Y.sub, var = TRUE)
    #' use iterated variance to obtain curve estimates and variances
    Fit.IV = ccb.fpc(Y.sub, n.boot = 100)
    
    #' for one subject, examine curve estimates, pointwise itervals
    EX = 4

    EX.IV = cbind(Fit.IV$Yhat[EX,],
                  Fit.IV$Yhat[EX,] + 1.96 * sqrt(Fit.IV$diag.var[EX,]),
                  Fit.IV$Yhat[EX,] - 1.96 * sqrt(Fit.IV$diag.var[EX,]))
    EX.MM = cbind(Fit.MM$Yhat[EX,],
                  Fit.MM$Yhat[EX,] + 1.96 * sqrt(Fit.MM$diag.var[EX,]),
                  Fit.MM$Yhat[EX,] - 1.96 * sqrt(Fit.MM$diag.var[EX,]))
    
    #' plot data for one subject, with curve and interval estimates
    d = as.numeric(colnames(cd4))
    plot(d[which(!is.na(Y.sub[EX,]))], Y.sub[EX,which(!is.na(Y.sub[EX,]))], type = 'o',
         pch = 19, cex=.75, ylim = range(0, 3400), xlim = range(d),
         xlab = "Months since seroconversion", lwd = 1.2, ylab = "Total CD4 Cell Count",
         main = "Est. & CI - Sampled Data")

    matpoints(d, EX.IV, col = 2, type = 'l', lty = c(1,2,2))
    matpoints(d, EX.MM, col = 4, type = 'l', lty = c(1,2,2))
    legend("topright", c("IV Est", "IV PW Int",
                         expression(paste("MM - ", hat(theta), " Est", sep = "")),
                         expression(paste("MM - ", hat(theta), " PW Int", sep = ""))),
           lty=c(1,2,1,2),
           col = c("red","red","blue","blue"))

    #' compare against my current refund method
    times <- as.numeric(colnames(Y.sub))
    data_fcrs <- tibble(c = row(Y.sub)[!is.na(Y.sub)],
                        y = Y.sub[!is.na(Y.sub)],
                        x = times[col(Y.sub)[!is.na(Y.sub)]])
                        


    fit_refund <- fit_mod_refund("fpca", data_fcrs)

    ydata <- tibble(.id = data_fcrs$c,
                    .index = data_fcrs$x,
                    .value = data_fcrs$y)

    Fit.MM_ydata = fpca.sc(ydata = ydata, var = TRUE)
    #' fits with 4 PCs

    Fit.MM_ydata$ef
    fit_refund$ef
    #' similar, but slightly different
    
})

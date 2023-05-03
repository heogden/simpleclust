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

    mod_fdapace_1 <- fit_mod_fdapace(data, 1)
    mod_fdapace <- fit_mod_fdapace(data)
    #mod_fdapace_AIC <- fit_mod_fdapace(data, optns = list(methodSelectK = "AIC"))
    #mod_fdapace_BIC <- fit_mod_fdapace(data, optns = list(methodSelectK = "BIC"))
    #' AIC and BIC both select one component here, same as mod_fdapace_1
    
    mod_refund <- fit_mod_refund("fpca", data, 1)
    mod_gamcat <- fit_mod_gamcat(data, 1)

    mod_flexl <- fit_mod_flexl(data)
    
    mod_gfpca <- fit_mod_gfpca("vb", data, 1)
    mod_gfpca_z_post <- fit_mod_gfpca("vb", data, 1, keep_z_post = TRUE)
    expect_gt(object.size(mod_gfpca_z_post), 10 * object.size(mod_gfpca))

    pred_data <- eta_data %>%
            group_by(c) %>%
        mutate(eta_hat_fdapace = predict_eta_fdapace(mod_fdapace, c[1], x),
               eta_hat_fdapace_1 = predict_eta_fdapace(mod_fdapace_1, c[1], x),
               eta_hat_refund = predict_eta_refund(mod_refund, c[1], x),
               eta_hat_gamcat = predict_eta_gamcat(mod_gamcat, c[1], x),
               eta_hat_flexl = predict_eta_flexl(mod_flexl, c[1], x))

    
    pred_data_l <- pred_data %>%
        pivot_longer(starts_with("eta_hat"), names_to = "method", names_prefix = "eta_hat_", values_to = "eta_hat") 

    pred_data_l %>%
        mutate(SE = (eta_hat - eta)^2) %>%
        group_by(method) %>%
        summarise(MSE = mean(SE))
    #' fdapace does better than refund here
    #' gamcat and flexl do better than either other approach

    cluster <- 1
    
    pred_data_l %>%
        filter(c == cluster) %>%
        ggplot() + 
        geom_line(aes(x = x, y = eta_hat)) +
        geom_line(aes(x = x, y = eta), linetype = "dashed") +
        geom_point(aes(x = x, y = y), data = data %>% filter(c == cluster)) +
        facet_wrap(~method)

    #' check estimated eigenfunctions
    curve(-get_efunction_fdapace(mod_fdapace_1, 1)(x), from = 0, to = 1)
    curve(get_efunction_gamcat(mod_gamcat, 1)(x), add = TRUE, col = 2)
    curve(get_efunction_flexl(mod_flexl, 1)(x)/0.408, add = TRUE, col = 3)
    abline(h = 1, lty = 2)

    #' RSS
    data %>%
        group_by(c) %>%
        mutate(eta_hat_fdapace_1 = predict_eta_fdapace(mod_fdapace_1, c[1], x)) %>%
        ungroup() %>%
        mutate(ss_fdapace_1 = (y - eta_hat_fdapace_1)^2,
               ss_true = (y - eta)^2) %>%
        summarise(rss_fdapace_1 = sum(ss_fdapace_1),
                  rss_true = sum(ss_true))
    #' so the true (straight line) eta is a better fit
    #' to the data than the (curve) eta_hat_fdapace_1
    #' problems in fdapace are not simply overfitting
        
    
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

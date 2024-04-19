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

    system.time(mod_ri <- fit_mod_lmer(data, random_slope = FALSE))
    system.time(mod_rs <- fit_mod_lmer(data, random_slope = TRUE))


    pred_data <- eta_data %>%
        mutate(eta_hat_fdapace = predict_eta_fdapace(mod_fdapace, c, x),
               eta_hat_refund = predict_eta_refund(mod_refund, c, x),
               eta_hat_refund_ccb = predict_eta_refund(mod_refund_ccb, c, x),
               eta_hat_flexl = predict_eta_flexl(mod_flexl, c, x),
               eta_hat_ri = predict_eta_lmer(mod_ri, c, x),
               eta_hat_rs = predict_eta_lmer(mod_rs, c, x))

    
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
    #' It matches ri model well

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



test_that("can add CI to predictions in some cases", {
    library(refund)
    library(tidyverse)
    #' modified from refund::ccb.fpc
    data(cd4)
    #' obtain a subsample of the data with 25 subjects
    set.seed(1236)
    sample = sample(1:dim(cd4)[1], 25)
    Y.sub = cd4[sample,]
    

    times <- as.numeric(colnames(Y.sub))
    data_fcrs <- tibble(c = row(Y.sub)[!is.na(Y.sub)],
                        y = Y.sub[!is.na(Y.sub)],
                        x = times[col(Y.sub)[!is.na(Y.sub)]])

    
    fit_fdapace <- fit_mod_fdapace(data_fcrs)
    fit_flexl <- fit_mod_flexl(data_fcrs) #' k = 2
    fit_refund <- fit_mod_refund(data_fcrs) #' k = 4
    fit_refund_ccb <- fit_mod_refund(data_fcrs, method = "ccb.fpc") #' k = 4
    fit_ri <- fit_mod_lmer(data_fcrs, FALSE)
    fit_rs <- fit_mod_lmer(data_fcrs, TRUE)

    
    system.time(fit_mgcv <- fit_mod_mgcv(data_fcrs))
    system.time(fit_mgcv_bam <- fit_mod_mgcv(data_fcrs, bam = TRUE))


    x_pred_data <- crossing(c = unique(data_fcrs$c),
                            x = seq(min(data_fcrs$x), max(data_fcrs$x), length.out = 100))
    
    
    pred_data <- x_pred_data %>%
        mutate(eta_hat_flexl = predict_eta_flexl(fit_flexl, c = c, x = x, interval = TRUE),
               eta_hat_refund = predict_eta_refund(fit_refund, c = c, x = x, interval = TRUE),
               eta_hat_refund_ccb = predict_eta_refund(fit_refund_ccb, c = c, x = x, interval = TRUE),
               eta_hat_ri = predict_eta_lmer(fit_ri, c = c, x = x, interval = TRUE),
               eta_hat_rs = predict_eta_lmer(fit_rs, c = c, x = x, interval = TRUE),
               eta_hat_mgcv = predict_eta_mgcv(fit_mgcv, c = c, x = x, interval = TRUE),
               eta_hat_fdapace = predict_eta_fdapace(fit_fdapace, c = c, x = x, interval = TRUE))



    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_flexl$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_flexl$lower, ymax = eta_hat_flexl$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_fcrs) + 
        facet_wrap(vars(c))

    
    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_refund$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_refund$lower, ymax = eta_hat_refund$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_fcrs) + 
        facet_wrap(vars(c))

    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_refund_ccb$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_refund_ccb$lower, ymax = eta_hat_refund_ccb$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_fcrs) + 
        facet_wrap(vars(c))

    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_ri$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_ri$lower, ymax = eta_hat_ri$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_fcrs) + 
        facet_wrap(vars(c))

    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_rs$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_rs$lower, ymax = eta_hat_rs$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_fcrs) + 
        facet_wrap(vars(c))

    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_mgcv$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_mgcv$lower, ymax = eta_hat_mgcv$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_fcrs) + 
        facet_wrap(vars(c))

     pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_fdapace$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_fdapace$lower, ymax = eta_hat_fdapace$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_fcrs) + 
        facet_wrap(vars(c))



    ydata <- tibble(.id = data_fcrs$c,
                    .index = data_fcrs$x,
                    .value = data_fcrs$y)

    Fit.MM_ydata = fpca.sc(ydata = ydata, var = TRUE)
    #' fits with 4 PCs

    Fit.MM_ydata$ef
    fit_refund$ef
    #' similar, but slightly different

    
    
})



#' judged by eye from Cole2010
h_CHS_raw <- read.csv(header = FALSE, col.names = c("x", "y"),
                      text = 
"
9.020940313627456, 134.2170587648502
9.364172822362427, 135.53724718980442
9.693395840944948, 136.9728078866023
10.03662834967992, 138.58096916469015
10.393870348567338, 140.13135274156105
10.765121837607204, 141.6815531878417
11.108354346342175, 143.1745253246761
11.493615325534488, 144.8973263522467
11.920904775184146, 146.7347671293001
12.292156264224012, 148.57294042871442
12.698431478644999, 150.35306133102642
13.06267822260864, 152.3065153369893
13.40591073134361, 154.31783860946427
13.7841669654597, 157.0198389029844
14.064356768508656, 159.60793196938266
14.344546571557615, 162.0808358945275
14.631741119682793, 164.89921567813758
14.918935667807972, 167.14164975548036
15.241153941314272, 169.61400428885452
15.654433900811481, 171.91238476151196
16.039694880003793, 173.34721293594893
16.466984329653453, 174.55111343610832
16.88026428915066, 175.40962964309753
17.335572719105215, 176.09481274643588
17.76286216875487, 176.54998382844775
18.204161108556978, 176.9473772092427
18.63845530328286, 177.287267584706
19.030721027551397, 177.48372092537315
19.500038947658396, 177.67916704779407
19.920323652231833, 177.8464568419674
20.326598866652816, 177.89874062547753
20.683840865540233, 177.89407079542673
"
)

h_CHS_orig <- splinefun(h_CHS_raw$x, h_CHS_raw$y)
h_CHS <- function(x) {
    h_CHS_orig(exp(x))
}


#' From Table 2 of Cole2010
find_Cov_re_CHS <- function() {
    sigma_a <- 6.1
    sigma_b <- 0.068
    sigma_c <- 0.15
    r_ab <- 0.33
    r_ac <- 0.36
    r_bc <- 0.28
    S_ab <- sigma_a * sigma_b * r_ab
    S_ac <- sigma_a * sigma_c * r_ac
    S_bc <- sigma_b * sigma_c * r_bc
    matrix(c(sigma_a^2, S_ab, S_ac,
             S_ab, sigma_b^2, S_bc,
             S_ac, S_bc, sigma_c^2),
           nrow = 3, ncol = 3)
}

    

simulate_sitar <- function(seed, h, x_range, Cov_re, sigma, n_clusters, n_obs_per_cluster) {
    set.seed(seed)
    c <- rep(1:n_clusters, each = n_obs_per_cluster)
    x <- runif(length(c), min = x_range[1], max = x_range[2])

    u <- mvtnorm::rmvnorm(n_clusters, sigma = Cov_re)
    alpha <- u[,1]
    beta <- u[,2]
    gamma <- u[,3]

    #' the model in Cole2010 is for log(age)
    mu_c <- function(x, c) {
        alpha[c] + h((log(x) - beta[c])/exp(-gamma[c]))
    }

    
    pred_data <- tidyr::crossing(x = seq(min(x), max(x), length.out = 100),
                          c = 1:n_clusters) %>%
        dplyr::mutate(mu_c = mu_c(x, c))
   
    mu <- alpha[c] + h((log(x) - beta[c])/exp(-gamma[c]))
    epsilon <- rnorm(length(mu), sd = sigma)
    
    y <- mu + epsilon

    data <- tibble(c = c,
                   x = x,
                   y = y,
                   mu = mu)
    list(data = data, pred_data = pred_data)
    
}


test_that("can reduce fitting time for slow case for mgcv with bam", {
    data <- simulate_sitar(1, h = h_CHS, x_range = c(9, 19),
                           Cov_re = find_Cov_re_CHS(), sigma = 0.79,
                           n_clusters = 100,
                           n_obs_per_cluster = 10)

    system.time(fit_mgcv <- fit_mod_mgcv(data$data))
    system.time(fit_mgcv_bam <- fit_mod_mgcv(data$data, bam = TRUE))

    #' fits look very similar

    x_pred_data <- crossing(c = unique(data$data$c),
                            x = seq(min(data$data$x), max(data$data$x), length.out = 100))
    
    pred_data <- x_pred_data %>%
        mutate(eta_hat_mgcv = predict_eta_mgcv(fit_mgcv, c = c, x = x, interval = TRUE),
               eta_hat_mgcv_bam = predict_eta_mgcv(fit_mgcv_bam, c = c, x = x, interval = TRUE)) %>%
        mutate(est_diff = eta_hat_mgcv$estimate - eta_hat_mgcv_bam$estimate,
               lower_diff = eta_hat_mgcv$lower - eta_hat_mgcv_bam$lower,
               upper_diff = eta_hat_mgcv$upper - eta_hat_mgcv_bam$upper)

    
    expect_lt(max(abs(pred_data$est_diff)), 0.001)
    expect_lt(max(abs(pred_data$lower_diff)), 0.001)
    expect_lt(max(abs(pred_data$upper_diff)), 0.001)
    
})

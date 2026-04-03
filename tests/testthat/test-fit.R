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

    x_full <- seq(0, 1, length.out = 100)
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

    x_grid <- seq(0, 1, length.out = 100)
    GP_fdapace <- get_GP_fdapace(mod_fdapace, x_grid)
    
    system.time(mod_refund <- fit_mod_refund(data))
    system.time(mod_refund_ccb <- fit_mod_refund(data, "ccb.fpc", n.boot = 25))

    system.time(mod_adastrumm <- fit_mod_adastrumm(data))
    GP_adastrumm <- get_GP_adastrumm(mod_adastrumm, x_grid)
    
    system.time(mod_ri <- fit_mod_lmer(data, random_slope = FALSE))
    system.time(mod_rs <- fit_mod_lmer(data, random_slope = TRUE))

    system.time(mod_gamm_ri <- fit_mod_gamm(data,
                                            z_fun = function(x){matrix(1, ncol = 1, nrow = length(x))},
                                            re_structure = "correlated"))
    
    system.time(mod_gamm_rs <- fit_mod_gamm(data,
                                            z_fun = function(x){cbind(1, x)},
                                            re_structure = "correlated"))

    GP_gamm_ri <- get_GP_gamm(mod_gamm_ri, x_grid)
    GP_gamm_rs <- get_GP_gamm(mod_gamm_rs, x_grid)


    system.time(mod_bayesFPCA <- fit_mod_bayesFPCA(data))


    system.time(mod_face <- fit_mod_face(data))
    
    #' can fit with L = 1 for bayesFPCA
    mod_bayesFPCA_1 <- fit_mod_bayesFPCA(data, optns = list(methodChooseL = "PVE",
                                                            PVEthreshold = 100,
                                                            Lmax = 1,
                                                            K = NULL,
                                                            seed = NULL))
    
    pred_data <- eta_data %>%
        mutate(#eta_hat_fdapace = predict_eta_fdapace(mod_fdapace, c, x),
               #eta_hat_refund = predict_eta_refund(mod_refund, c, x),
               #eta_hat_refund_ccb = predict_eta_refund(mod_refund_ccb, c, x),
               eta_hat_adastrumm = predict_eta_adastrumm(mod_adastrumm, c, x),
               #eta_hat_ri = predict_eta_lmer(mod_ri, c, x),
               #eta_hat_rs = predict_eta_lmer(mod_rs, c, x),
               eta_hat_gamm_ri = predict_eta_gamm(mod_gamm_ri, as.factor(c), x),
               eta_hat_gamm_rs = predict_eta_gamm(mod_gamm_rs, as.factor(c), x),
               #eta_hat_bayesFPCA = predict_eta_bayesFPCA(mod_bayesFPCA, c, x),
               #eta_hat_bayesFPCA_1 = predict_eta_bayesFPCA(mod_bayesFPCA_1, c, x),
               #eta_hat_face = predict_eta_face(mod_face, c, x)
               )
    #' ignoring random terms in gamm.
    #' Could try fitting with gam or bam instead, using special terms

    pred_data_ci <- eta_data %>%
        mutate(eta_hat_gamm_ri = predict_eta_gamm(mod_gamm_ri, as.factor(c), x, interval = TRUE),
               eta_hat_adastrumm = predict_eta_adastrumm(mod_adastrumm, c, x, interval = TRUE))

    pred_data_ci_l <- pred_data_ci %>%
        pivot_longer(starts_with("eta_hat"), names_to = "method", names_prefix = "eta_hat_", values_to = "eta_hat")

    pred_data_ci_l %>%
        mutate(covers = (eta >= eta_hat$lower) & (eta <= eta_hat$upper),
               width = (eta_hat$upper - eta_hat$lower)) %>%
        group_by(method) %>%
        summarise(coverage = mean(covers),
                  width = mean(width))
    #' GAMM is over-covering a bit, and giving wider intervals

    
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
    #' adastrumm does better than either other approach
    #' It matches ri model well

    #' check estimated eigenfunctions
    curve(-get_efunction_fdapace(mod_fdapace, 1)(x), from = 0, to = 1)
    curve(get_efunction_bayesFPCA(mod_bayesFPCA_1, 1)(x), add = TRUE, col = 2)
    curve(get_efunction_adastrumm(mod_adastrumm, 1)(x)/0.56, add = TRUE, col = 3)
    abline(h = 1, lty = 2)

    #' RSS
    data %>%
        mutate(eta_hat_fdapace = predict_eta_fdapace(mod_fdapace, c, x),
               eta_hat_refund = predict_eta_refund(mod_refund, c, x),
               eta_hat_refund_ccb = predict_eta_refund(mod_refund_ccb, c, x),
               eta_hat_adastrumm = predict_eta_adastrumm(mod_adastrumm, c, x)) %>%
        mutate(ss_fdapace = (y - eta_hat_fdapace)^2,
               ss_refund = (y - eta_hat_refund)^2,
               ss_refund_ccb = (y - eta_hat_refund_ccb)^2,
               ss_adastrumm = (y - eta_hat_adastrumm)^2,
               ss_true = (y - eta)^2) %>%
        summarise(rss_fdapace = sum(ss_fdapace),
                  rss_refund = sum(ss_refund),
                  rss_refund_ccb = sum(ss_refund_ccb),
                  rss_adastrumm = sum(ss_adastrumm),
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
    data_simpleclust <- tibble(c = row(Y.sub)[!is.na(Y.sub)],
                        y = Y.sub[!is.na(Y.sub)],
                        x = times[col(Y.sub)[!is.na(Y.sub)]])

    fit_fdapace <- fit_mod_fdapace(data_simpleclust)
    fit_adastrumm <- fit_mod_adastrumm(data_simpleclust) #' k = 2
    fit_refund <- fit_mod_refund(data_simpleclust) #' k = 4
    fit_refund_ccb <- fit_mod_refund(data_simpleclust, method = "ccb.fpc") #' k = 4
    fit_ri <- fit_mod_lmer(data_simpleclust, FALSE)
    fit_rs <- fit_mod_lmer(data_simpleclust, TRUE)

    fit_bayesFPCA <- fit_mod_bayesFPCA(data_simpleclust)
    
    system.time(fit_mgcv <- fit_mod_mgcv(data_simpleclust))
    system.time(fit_mgcv_bam <- fit_mod_mgcv(data_simpleclust, bam = TRUE))


    x_pred_data <- crossing(c = unique(data_simpleclust$c),
                            x = seq(min(data_simpleclust$x), max(data_simpleclust$x), length.out = 100))
    
    
    pred_data <- x_pred_data %>%
        mutate(eta_hat_adastrumm = predict_eta_adastrumm(fit_adastrumm, c = c, x = x, interval = TRUE),
               eta_hat_refund = predict_eta_refund(fit_refund, c = c, x = x, interval = TRUE),
               eta_hat_refund_ccb = predict_eta_refund(fit_refund_ccb, c = c, x = x, interval = TRUE),
               eta_hat_ri = predict_eta_lmer(fit_ri, c = c, x = x, interval = TRUE),
               eta_hat_rs = predict_eta_lmer(fit_rs, c = c, x = x, interval = TRUE),
               eta_hat_mgcv = predict_eta_mgcv(fit_mgcv, c = c, x = x, interval = TRUE),
               eta_hat_fdapace = predict_eta_fdapace(fit_fdapace, c = c, x = x, interval = TRUE),
               eta_hat_bayesFPCA = predict_eta_bayesFPCA(fit_bayesFPCA, c = c, x = x, interval = TRUE))


    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_adastrumm$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_adastrumm$lower, ymax = eta_hat_adastrumm$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_simpleclust) + 
        facet_wrap(vars(c))

    
    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_refund$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_refund$lower, ymax = eta_hat_refund$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_simpleclust) + 
        facet_wrap(vars(c))

    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_refund_ccb$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_refund_ccb$lower, ymax = eta_hat_refund_ccb$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_simpleclust) + 
        facet_wrap(vars(c))

    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_ri$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_ri$lower, ymax = eta_hat_ri$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_simpleclust) + 
        facet_wrap(vars(c))

    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_rs$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_rs$lower, ymax = eta_hat_rs$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_simpleclust) + 
        facet_wrap(vars(c))

    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_mgcv$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_mgcv$lower, ymax = eta_hat_mgcv$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_simpleclust) + 
        facet_wrap(vars(c))

     pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_fdapace$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_fdapace$lower, ymax = eta_hat_fdapace$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_simpleclust) + 
        facet_wrap(vars(c))

    pred_data %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = eta_hat_bayesFPCA$estimate)) +
        geom_ribbon(aes(ymin = eta_hat_bayesFPCA$lower, ymax = eta_hat_bayesFPCA$upper), alpha = 0.2) +
        geom_point(aes(y = y), data = data_simpleclust) + 
        facet_wrap(vars(c))
    #' wide confidence bands in all cases

    fit_bayesFPCA$mod$cumulated_pve
    #' only identifying one FPC



    ydata <- tibble(.id = data_simpleclust$c,
                    .index = data_simpleclust$x,
                    .value = data_simpleclust$y)

    Fit.MM_ydata = fpca.sc(ydata = ydata, var = TRUE)
    #' fits with 4 PCs

    Fit.MM_ydata$ef
    fit_refund$ef
    #' similar, but slightly different

    
    
})

#' not best way to do this!
#' to get sitar and strend simualtion code
source("../simpleclustsim/R/simulate.R")

test_that("can reduce fitting time for slow case for mgcv with bam", {

    data_full <- simulate("sitar", list(n_clusters = 100, n_obs_per_cluster = 5, dropout = 0), 1)
    data <- data_full$data

    system.time(fit_mgcv <- fit_mod_mgcv(data))
    system.time(fit_mgcv_bam <- fit_mod_mgcv(data, bam = TRUE))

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

test_that("sitar fitting works", {
    data_full <- simulate("sitar", list(n_clusters = 100, n_obs_per_cluster = 5, dropout = 0), 1)
    data <- data_full$data
    mod <- fit_mod_sitar(data, 5)

    pred_data <- data_full$pred_data
    pred_data$mu_c_hat <-  predict_eta_sitar(mod, c, x, interval = FALSE)

    pred_data %>%
        filter(c <= 20) %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = mu_c), linetype = "dashed") +
        geom_line(aes(y = mu_c_hat)) +
        facet_wrap(vars(c))
    
})


test_that("MME fitting works", {
    data_full <- simulate("sitar", list(n_clusters = 100, n_obs_per_cluster = 10, dropout = 0), 1)
    data <- data_full$data

    mod_pop <- fit_mod_mm(1:100, data, start = c(a1 = 60, b1 = 530, c1 = 50))

    mod <- fit_mod_mme(data, start = coef(mod_pop))

    pred_data <- data_full$pred_data %>%
        mutate(mu_c_hat = predict_eta_mme(mod, c, x, interval = FALSE),
               mu_hat = predict(mod_pop, newdata = data.frame(x = x)))

    pred_data %>%
        filter(c <= 20) %>%
        ggplot(aes(x = x)) +
        geom_line(aes(y = mu_c), linetype = "dashed") +
        geom_line(aes(y = mu_c_hat)) +
        geom_line(aes(y = mu_hat), colour = "red") +
        geom_point(aes(y = y), data = data %>% filter(c <= 20)) + 
        facet_wrap(vars(c), scales = "free")
    #' fit is very bad, with lots of failures, for this simulated sitar data
    #' probably due to the importance of the starting parameters
    #' and/or scaling of variables x and y
    
})

test_that("can find RS with two obs per cluster", {
    data_full <- simulate("sc", list(n_clusters = 200), 1)
    data <- data_full$data
    mod <- fit_mod_lmer(data, TRUE)
})

devtools::load_all("../simpleclustsim/")

test_that("GAMM extracts correct mean with Direct method", {
    data_full <- simulate("strend", list(n_clusters = 50, n_obs_per_cluster = 3), 1)
        
    data <- data_full$data
    z_fun <- data_full$z_fun

    mod <- fit_mod_gamm(data, nbasis = 10, z_fun = z_fun, re_structure = "correlated")

    x_grid <- seq(min(data$x), max(data$x), length.out = 100)
    GP <- get_GP_gamm(mod, x_grid)
    GP0 <- data_full$GP0

    expect_equal(GP$Empirical$m, GP$EmpiricalCorrected$m)

    plot(GP$Direct$x_poss, GP$Empirical$m, type = "l", ylim = c(-1, 6))
    lines(GP$Direct$x_poss, GP$Direct$m, col = 2)
    lines(GP0$x_poss, GP0$m, lty = 2)

    expect_lte(mean(abs(GP$Direct$m - GP$Empirical$m)), 0.5)

    #' Problem: the GAM part is essentially intercept only
    mgcv::predict.gam(mod$gam, newdata = list(x = x_grid))
    re <- get_subject_ranef_gamm(mod)
    colMeans(re[,1:2])
    #' So u2 has a high mean.

    #' we could adjust it?
    m_adj <- mgcv::predict.gam(mod$gam, newdata = list(x = x_grid)) + mean(re[,1]) * z_fun(x_grid)[,1] + mean(re[,2]) * z_fun(x_grid)[,2]

    lines(x_grid, m_adj, col = 3)
    #' this matches the Empirical approach exactly, so no need for new code

    find_d_C_bar_GP(GP0, GP$Empirical)
    find_d_C_bar_GP(GP0, GP$EmpiricalCorrected)
    find_d_C_bar_GP(GP0, GP$Direct)
    #' worth including corrected version in simulations

    system.time(mod_adastrumm <- fit_mod_adastrumm(data))
    GP_adastrumm <- get_GP_adastrumm(mod_adastrumm, x_grid)
    C <- GP_adastrumm$EmpiricalCorrected$C
    expect_lte(max(abs(C - t(C))), 1e-5)

    find_d_C_bar_GP(GP0, GP_adastrumm$FPC)
    find_d_C_bar_GP(GP0, GP_adastrumm$Empirical)
    find_d_C_bar_GP(GP0, GP_adastrumm$EmpiricalCorrected)
    #' worth including corrected version in simulations
})

test_that("Check the impact of K on Oracle-MM", {
    data_full <- simulate("sitar", list(n_clusters = 50, n_obs_per_cluster = 3, dropout = FALSE), 1)

    data <- data_full$data
    z_fun <- data_full$z_fun

    #' will truncate to 3 because there are only 3 obs per cluster
    expect_warning(mod_4_Corr <- fit_mod_gamm(data, nbasis = 10, z_fun = z_fun,
                                              re_structure = "correlated"),
                   "Truncating the number of random effects to 3")
     expect_warning(mod_4_Ind <- fit_mod_gamm(data, nbasis = 10, z_fun = z_fun,
                                              re_structure = "independent"),
                   "Truncating the number of random effects to 3")

    #' repeat with larger n_i
    data_full <- simulate("sitar", list(n_clusters = 50, n_obs_per_cluster = 10, dropout = FALSE), 1)

    data <- data_full$data
    z_fun <- data_full$z_fun

    mod_4_Corr <- fit_mod_gamm(data, nbasis = 10, z_fun = z_fun,
                               re_structure = "correlated")
    mod_4_Ind <- fit_mod_gamm(data, nbasis = 10, z_fun = z_fun,
                              re_structure = "independent")

    #' The correlated version gives a warning
    #' how similar or different are these two?
    x_grid <- seq(min(data$x), max(data$x), length.out = 100)
    GP_4_Corr <- get_GP_gamm(mod_4_Corr, x_grid)
    GP_4_Ind <- get_GP_gamm(mod_4_Ind, x_grid)
    GP0_emp <- data_full$GP0_emp
    GP0 <- data_full$GP0

    find_d_C_bar_GP(GP0_emp, GP_4_Corr$EmpiricalCorrected)
    find_d_C_bar_GP(GP0_emp, GP_4_Ind$EmpiricalCorrected)
    #' (Direct does badly for GP_4_Ind)
    #' So quite similar

    mod_AdaStruMM <- fit_mod_adastrumm(data)
    mod_AdaStruMM$k
    #' estimates K as 4

    GP_AdaStruMM <- get_GP_adastrumm(mod_AdaStruMM, x_grid)

    find_d_C_bar_GP(GP0, GP_AdaStruMM$EmpiricalCorrected)
    #' matches Oracle-MM reasonably well

    #' What happens if we reduce tolerance for K in AdaStruMM?
    mod_AdaStruMM_smalltol <- fit_mod_adastrumm(data, k_tol = 1e-4)
    mod_AdaStruMM_smalltol$k
    #' estimates K as 5

    GP_AdaStruMM_smalltol <- get_GP_adastrumm(mod_AdaStruMM_smalltol, x_grid)
    find_d_C_bar_GP(GP0, GP_AdaStruMM_smalltol$EmpiricalCorrected)
    #' reduces the error

    mod_AdaStruMM_tinytol <- fit_mod_adastrumm(data, k_tol = 1e-6)
    mod_AdaStruMM_tinytol$k
    #' still estimates K as 5.
    #' Can we use much smaller default k_tol without bad consequences?

    mod_AdaStruMM_tinytol_20 <- fit_mod_adastrumm(data, nbasis = 20, k_tol = 1e-6)
    mod_AdaStruMM_tinytol_20$k
    #' estimates K as 6
    GP_AdaStruMM_tinytol_20 <- get_GP_adastrumm(mod_AdaStruMM_tinytol_20, x_grid)
    find_d_C_bar_GP(GP0, GP_AdaStruMM_tinytol_20$EmpiricalCorrected)
    #' Similar to nbasis = 10 version


    #' repeat with larger d as well
    data_full <- simulate("sitar", list(n_clusters = 300, n_obs_per_cluster = 10, dropout = FALSE), 1)

    data <- data_full$data
    z_fun <- data_full$z_fun

    mod_4_Corr <- fit_mod_gamm(data, nbasis = 10, z_fun = z_fun,
                               re_structure = "correlated")
    mod_4_Ind <- fit_mod_gamm(data, nbasis = 10, z_fun = z_fun,
                              re_structure = "independent")

    #' The correlated version gives a warning
    #' how similar or different are these two?
    x_grid <- seq(min(data$x), max(data$x), length.out = 100)
    GP_4_Corr <- get_GP_gamm(mod_4_Corr, x_grid)
    GP_4_Ind <- get_GP_gamm(mod_4_Ind, x_grid)
    GP0 <- data_full$GP0_emp

    find_d_C_bar_GP(GP0, GP_4_Corr$EmpiricalCorrected)
    find_d_C_bar_GP(GP0, GP_4_Ind$EmpiricalCorrected)
    #' So quite similar

    mod_AdaStruMM <- fit_mod_adastrumm(data)
    mod_AdaStruMM$k
    #' estimates K as 4

    GP_AdaStruMM <- get_GP_adastrumm(mod_AdaStruMM, x_grid)

    find_d_C_bar_GP(GP0, GP_AdaStruMM$EmpiricalCorrected)
    #' matches Oracle-MM well

    #' What happens if we reduce tolerance for K in AdaStruMM?
    mod_AdaStruMM_smalltol <- fit_mod_adastrumm(data, k_tol = 1e-4)
    mod_AdaStruMM_smalltol$k
    #' estimates K as 5

    GP_AdaStruMM_smalltol <- get_GP_adastrumm(mod_AdaStruMM_smalltol, x_grid)
    find_d_C_bar_GP(GP0, GP_AdaStruMM_smalltol$EmpiricalCorrected)
    #' reduces the error by quite a lot (~ half the regular tol in terms of root error)

    mod_AdaStruMM_tinytol <- fit_mod_adastrumm(data, k_tol = 1e-6)
    mod_AdaStruMM_tinytol$k
    #' estimates K as 6
    
    GP_AdaStruMM_tinytol <- get_GP_adastrumm(mod_AdaStruMM_tinytol, x_grid)
    find_d_C_bar_GP(GP0, GP_AdaStruMM_tinytol$EmpiricalCorrected)
    #' reduces the error slightly from K = 5 case.
})

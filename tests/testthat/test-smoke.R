test_that("simpleclust exports key fitting wrappers", {
    expect_true(is.function(fit_mod_fdapace))
    expect_true(is.function(predict_eta_fdapace))
    expect_true(is.function(get_GP_emp))
})

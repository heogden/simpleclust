#' @export
get_GP_fpc <- function(f0, f) {
    function(x) {
        m <- f0(x)
        f_x <- f(x)

        C <- matrix(rowSums(apply(f_x, 2, function(x){outer(x, x)})),
                      nrow = length(x), ncol = length(x))
        
        list(x_poss = x, m = m, C = C)
    }
}


#' @export
get_GP_emp <- function(pred_fun, c_poss, mod) {
    function(x) {
        x_pred <- expand.grid(x = x, c = c_poss)
        pred <- pred_fun(mod, c = x_pred$c, x = x_pred$x)
        pred_mat <- matrix(pred, nrow = length(x))
        m <- rowMeans(pred_mat)

        resid_mat <- pred_mat - m

        outer_resids <- apply(resid_mat, 2, function(x){outer(x, x)})
        C <- matrix(rowMeans(outer_resids), nrow = length(x), ncol = length(x))
        list(x_poss = x, m = m, C = C)
    }
}

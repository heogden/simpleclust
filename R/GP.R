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

#' @export
get_fpc_from_C <- function(x, C, K) {
    stopifnot(is.numeric(x), is.matrix(C), length(x) == nrow(C), nrow(C) == ncol(C))
    m <- length(x)
    if (K > m) stop("K cannot exceed length(x).")

    # Symmetrise C to reduce numerical asymmetry from smoothing
    C <- 0.5 * (C + t(C))

    # Trapezoidal-rule weights for an irregular grid
    w <- numeric(m)
    w[1]   <- (x[2] - x[1]) / 2
    w[m]   <- (x[m] - x[m-1]) / 2
    if (m > 2) {
        w[2:(m-1)] <- (x[3:m] - x[1:(m-2)]) / 2
    }

    # Build W^(1/2) and W^(-1/2)
    sqrtw    <- sqrt(w)
    invsqrtw <- 1 / sqrtw

    # Symmetric eigenproblem: A = W^(1/2) C W^(1/2)
    # Implement via elementwise scaling to avoid huge diag matrices:
    A <- (sqrtw * C) * sqrtw  #' left- and right-scale

    eig <- eigen(A, symmetric = TRUE)

    # Keep top K
    lambda <- pmax(eig$values[1:K], 0)

    U <- eig$vectors[, 1:K, drop = FALSE]

    # Recover phi on the grid: Phi = W^(-1/2) U
    Phi <- invsqrtw * U

    # Now f[i,j] = sqrt(lambda[j]) * Phi[i,j]
    sweep(Phi, 2, sqrt(lambda), `*`)
}


#' @export
get_fpc_emp <- function(pred_fun, c_poss, mod, K) {
    function(x) {
        GP <- get_GP_emp(pred_fun, c_poss, mod)(x)
        list(K = K, f0 = GP$m, f = get_fpc_from_C(x, GP$C, K))
    }
    
}

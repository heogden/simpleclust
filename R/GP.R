#' @export
get_GP_fpc <- function(f0, f) {
    function(x) {
        m <- f0(x)
        f_x <- f(x)

        C <- matrix(rowSums(apply(f_x, 2, function(x){outer(x, x)})),
                      nrow = length(x), ncol = length(x))
        
        list(m = m, C = C)
    }
}

rmulti <-
function(p) {
    if (is.vector(p)) p <- t(p)
    n <- nrow(p)
    .Call("rmulti_call",p,as.integer(n),as.integer(ncol(p)),PACKAGE="poLCA")
}

poLCA.ylik.C <-
function(vp,y,y.t=NULL,nobs=NULL) {
    if (is.null(y.t)) y.t <- as.integer(t(y))
    if (is.null(nobs)) nobs <- dim(y)[1]
    ret <-  .C("ylik",
                as.double(vp$vecprobs),
                y.t,
                as.integer(nobs),
                as.integer(length(vp$numChoices)),
                as.integer(vp$numChoices),
                as.integer(vp$classes),
                lik = double(nobs*vp$classes),
                PACKAGE = "poLCA"
            )
    ret$lik <- matrix(ret$lik,ncol=vp$classes,byrow=TRUE)
    return(ret$lik)
}

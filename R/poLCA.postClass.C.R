poLCA.postClass.C <-
function(prior,vp,y,y.t=NULL,nobs=NULL) {
    if (is.null(y.t)) y.t <- as.integer(t(y))
    if (is.null(nobs)) nobs <- dim(y)[1]
    ret <-  .C("postclass",
                as.double(t(prior)),
                as.double(vp$vecprobs),
                y.t,
                as.integer(length(vp$numChoices)),
                as.integer(nobs),
                as.integer(vp$numChoices),
                as.integer(vp$classes),
                posterior = double(nobs*vp$classes),
                PACKAGE = "poLCA"
            )
    ret$posterior <- matrix(ret$posterior,ncol=vp$classes,byrow=TRUE)
    return(ret$posterior)
}

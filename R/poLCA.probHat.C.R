poLCA.probHat.C <-
function(rgivy,y,vp,y.t=NULL,nobs=NULL) {
    if (is.null(y.t)) y.t <- as.integer(t(y))
    if (is.null(nobs)) nobs <- dim(y)[1]
    ret <-  .C("probhat",
                y.t,
                as.double(t(rgivy)),
                as.integer(length(vp$numChoices)),
                as.integer(nobs),
                as.integer(vp$numChoices),
                as.integer(vp$classes),
                ph = double(sum(vp$numChoices)*vp$classes),
                PACKAGE = "poLCA"
            )
    return(ret$ph)
}

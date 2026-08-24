poLCA.postProbS1.C <-
function(prior, vp, y.t, nobs, has.missing=TRUE) {
    ret <- .Call("postclass_probhat_s1_call",
                 as.double(prior),
                 as.double(vp$vecprobs),
                 y.t,
                 as.integer(length(vp$numChoices)),
                 as.integer(nobs),
                 as.integer(vp$numChoices),
                 as.integer(vp$classes),
                 as.logical(has.missing),
                 PACKAGE = "poLCA"
            )
    list(
        posterior = matrix(ret[[1]], ncol=vp$classes, byrow=TRUE),
        vecprobs = ret[[2]]
    )
}

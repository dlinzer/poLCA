library(poLCA)

normalize_rows <- function(x) {
    x / rowSums(x)
}

make_probabilities <- function(classes) {
    set.seed(9101)
    list(
        normalize_rows(matrix(runif(classes * 3L), nrow = classes)),
        normalize_rows(matrix(runif(classes * 2L), nrow = classes)),
        normalize_rows(matrix(runif(classes * 4L), nrow = classes))
    )
}

check_fused_step <- function(y, prior) {
    classes <- ncol(prior)
    vp <- poLCA:::poLCA.vectorize(make_probabilities(classes))
    y.t <- as.integer(t(y))
    nobs <- nrow(y)
    has.missing <- any(y == 0L)

    posterior.reference <- poLCA:::poLCA.postClass.C(
        prior, vp, y, y.t, nobs
    )
    probabilities.reference <- poLCA:::poLCA.probHat.C(
        posterior.reference, y, vp, y.t, nobs
    )

    if (all(prior == matrix(prior[1L, ], nrow = nobs,
                            ncol = classes, byrow = TRUE))) {
        fused <- poLCA:::poLCA.postProbS1.C(
            prior[1L, ], vp, y.t, nobs, has.missing
        )
    } else {
        fused <- poLCA:::poLCA.postProb.C(
            prior, vp, y.t, nobs, has.missing
        )
    }

    stopifnot(
        identical(posterior.reference, fused$posterior),
        identical(probabilities.reference, fused$vecprobs)
    )
}

set.seed(9102)
nobs <- 120L
classes <- 3L
y.complete <- cbind(
    sample.int(3L, nobs, replace = TRUE),
    sample.int(2L, nobs, replace = TRUE),
    sample.int(4L, nobs, replace = TRUE)
)
y.missing <- y.complete
y.missing[seq(1L, nobs, by = 11L), 1L] <- 0L
y.missing[seq(4L, nobs, by = 13L), 3L] <- 0L

prior.shared <- matrix(c(.2, .5, .3), nrow = nobs,
                       ncol = classes, byrow = TRUE)
prior.varying <- normalize_rows(matrix(runif(nobs * classes),
                                       nrow = nobs, ncol = classes))

check_fused_step(y.complete, prior.shared)
check_fused_step(y.missing, prior.shared)
check_fused_step(y.complete, prior.varying)
check_fused_step(y.missing, prior.varying)

rmulti_reference <- function(p) {
    if (is.vector(p)) p <- t(p)
    n <- nrow(p)
    p <- matrix(p[, -ncol(p)], nrow = n)
    thresh <- matrix(apply(p, 1, cumsum), nrow = n,
                     ncol = ncol(p), byrow = TRUE)
    vals <- matrix(runif(n), ncol = ncol(thresh), nrow = n)
    rowSums(vals > thresh) + 1
}

check_rmulti <- function(p, seed) {
    set.seed(seed)
    reference <- rmulti_reference(p)
    reference.seed <- .Random.seed

    set.seed(seed)
    candidate <- rmulti(p)
    candidate.seed <- .Random.seed

    stopifnot(
        identical(reference, candidate),
        identical(reference.seed, candidate.seed)
    )
}

set.seed(9103)
p <- normalize_rows(matrix(runif(200L * 8L), nrow = 200L, ncol = 8L))
check_rmulti(p, 9104)
check_rmulti(c(.2, .3, .5), 9105)

posterior.with.ties <- matrix(
    c(.4, .4, .2,
      .1, .7, .2,
      .3, .3, .4),
    nrow = 3L,
    byrow = TRUE
)
stopifnot(identical(
    apply(posterior.with.ties, 1L, which.max),
    max.col(posterior.with.ties, ties.method = "first")
))

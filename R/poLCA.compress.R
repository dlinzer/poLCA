poLCA.compress <-
function(y,w=NULL) {
# w: optional observation weights; freq becomes the sum of weights in each
# cell (equals the original cell counts when w is NULL or all 1).
    ord <- do.call(order,data.frame(y))
    ym.sorted <- y[ord,]
    w.sorted <- if (is.null(w)) rep(1,nrow(ym.sorted)) else w[ord]
    vars <- ncol(ym.sorted)
    datamat <- ym.sorted[1,]
    freq <- w.sorted[1]
    curpos <- 1
    for (i in 2:nrow(ym.sorted)) {
        if (sum(ym.sorted[i,] == ym.sorted[i-1,])==vars) {
            freq[curpos] <- freq[curpos]+w.sorted[i]
        } else {
            datamat <- rbind(datamat,ym.sorted[i,])
            freq <- c(freq,w.sorted[i])
            curpos <- curpos+1
        }
    }
    rownames(datamat) <- c(1:length(freq))
    ret <- list(datamat=datamat,freq=freq)
    return(ret)
}

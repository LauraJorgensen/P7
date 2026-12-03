signature.compare <- function(W1,W2){
  k <- ncol(W1)
  best.cosine <- numeric(k)
  matched <- numeric(k)
  c <- sapply(1:k, function(y) sapply(1:k, function(x) cosine(W1[,x],W2[,y])))
  c <- as.matrix(c)
  distmat <- c
  for (i in 1:k){
    best <- max(c)
    remove = which(c == best, arr.ind = TRUE)
    c[remove[1,1],] <- 0
    c[,remove[1,2]] <- 0
    best.cosine[remove[1,1]] <- best
    matched[remove[1,1]] <- remove[1,2]
  }
  Output <- list()
  Output$matches <- matched
  Output$cosine <- best.cosine
  Output$distmat <- distmat
  return(Output)
}


mh_rur <- function(y, h) {
   y^h * 2 * (-log(1-tau)) / ((1-y) * (-log(1-mu))) *
      (log(1-y)/log(1-mu)) * (1-tau)^((log(1-y)/log(1-mu))^2)
}

tau <- 0.5
param <- matrix(NA, nrow=9, ncol=1)
param[1,] <- .1
param[2,] <- .2
param[3,] <- .3
param[4,] <- .4
param[5,] <- .5
param[6,] <- .6
param[7,] <- .7
param[8,] <- .8
param[9,] <- .9

momen <- matrix(NA, nrow=9, ncol=8)
colnames(momen) <- c("$mu$", "$E(Y)$", "$E(Y^2)$", "$E(Y^3)$", "$E(Y^4)$", "var", "skew", "kurt")
rownames(momen) <- rep("", 9)

mh <- matrix(NA, 4)
for(i in 1:9){
   mu <- param[i,1]
   for(j in 1:4){
      mh_j <- integrate(mh_rur, 0, 1, h=j, rel.tol=1e-12)
      mh[j] <- mh_j$value
   }
   var <- mh[2] - mh[1]^2
   skew <- (mh[3] - 3*mh[2]*mh[1] + 2*mh[1]^3) / var^(3/2)
   kurt <- (mh[4] - 4*mh[3]*mh[1] - 3*mh[2]^2 + 12*mh[2]*mh[1]^2 - 6*mh[1]^4) / var^2
   momen[i,] <- c(mu, mh, var, skew, kurt)
}
print(momen)

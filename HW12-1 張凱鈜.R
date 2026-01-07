H3 <- matrix(c(1,1/2,1/3,1/2,1/3,1/4,1/3,1/4,1/5), nrow=3)

H3.chol <- chol(H3)

chol2inv(H3.chol)

b <- seq(1, 3)
y <- forwardsolve(t(H3.chol), b)
backsolve(H3.chol, y) 

H3.qr <- qr(H3)
H3.qr

Q <- qr.Q(H3.qr)
Q

t(Q)%*%Q
#[,1]         [,2]         [,3]
#[1,] 1.000000e+00 2.775558e-17 0.000000e+00
#[2,] 2.775558e-17 1.000000e+00 1.110223e-16
#[3,] 0.000000e+00 1.110223e-16 1.000000e+00
R <- qr.R(H3.qr)
R
#[,1]       [,2]         [,3]
#[1,] -1.166667 -0.6428571 -0.450000000
#[2,]  0.000000 -0.1017143 -0.105337032
#[3,]  0.000000  0.0000000  0.003901372

H3i = qr.solve(R)%*% t(Q)
H3i%*%H3
#[,1]          [,2]          [,3]
#[1,] 1.000000e+00 -1.776357e-15 -1.776357e-15
#[2,] 0.000000e+00  1.000000e+00  0.000000e+00
#[3,] 7.105427e-15  7.105427e-15  1.000000e+00

kappa(H3)
#[1] 646.2247

x1 <- seq(1,5)
outer(x1, x1,"/")  # or outer(x1, x1,function(x,y) x / y
outer(x1, x1,function(x,y)cos(-x)/ sin(y))

outer(x1, x1,"-")

M <- matrix(1:6, ncol =2 )
kronecker(4,M)

diag(1, 3)

M

kronecker(diag(1, 3), M)

A = matrix(rep(1,9),ncol=3)
A

kronecker(A,M)

apply(H3,1,sum)

apply(H3,2,sum)

M3=array(1:60,dim=c(3,4,5))
M3

apply(M3,c(2,3),sum)

f <- function (x){
  abs(x - 3.5) + (x -2)^2
}

curve(f, from = 1, to =5)

golden <- function (f, a, b, tol = 0.0000001){ 
     ratio <- 2 / (sqrt(5) + 1)
     x1 <- b - ratio * (b - a)
     x2 <- a + ratio * (b - a)
     f1 <- f(x1)
     f2 <- f(x2)
     while(abs(b - a) > tol) {
         if (f2 > f1) {
             b <- x2
             x2 <- x1
             f2 <- f1
             x1 <- b - ratio * (b - a)
             f1 <- f(x1)
                    } else {
                        a <- x1
                        x1 <- x2
                        f1 <- f2
                        x2 <- a + ratio * (b - a)
                        f2 <- f(x2)
                      }
            }
        return((a + b) / 2)
        }
golden(f, 1, 5) 
#[1] 2.5

f <- function(x) exp(-x) + x^4
curve(f, from = -1, to = 4)

f <- function(x) exp(-x) + x^4
fprime <- function(x) -exp(-x) + 4 * x^3
fprimeprime <- function(x) exp(-x) + 12 * x^2
x <- c(3, rep(NA, 6))
fval <- rep(NA, 7)
fprimeval <- rep(NA, 7)
fprimeprimeval <- rep(NA, 7)
for (i in 1:6) {
     fval[i] <- f(x[i])
     fprimeval[i] <- fprime(x[i])
     fprimeprimeval[i] <- fprimeprime(x[i])
     x[i + 1] <- x[i]- fprimeval[i] / fprimeprimeval[i]  }
data.frame(x, fval, fprimeval, fprimeprimeval)






#primeira derivada

tau <- .2
mu <- .2
y <- .2

expand_primeira <- 
  -(2 * log(1 - tau) *
      (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2) *
      (2 * log(1 - tau) * log(1 - y)^2 -
         log(1 - mu)^2 * (log(1 - y) - 1))) /
  ((y - 1)^2 * log(1 - mu)^4)

print(expand_primeira)



simplificada_primeira <- 
  -(2 * log(1 - tau) * (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2)) /
  ((y - 1)^2 * log(1 - mu)^4) *
  (2 * log(1 - tau) * log(1 - y)^2 -
     log(1 - mu)^2 * (log(1 - y) - 1))


print(simplificada_primeira)


#segunda derivada


expandida_segunda <- 
  -(2 * log(1 - tau) *
      (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2) *
      (-6 * log(1 - mu)^2 * log(1 - tau) *
         (log(1 - y) - 1) * log(1 - y) +
         log(1 - mu)^4 * (2 * log(1 - y) - 3) +
         4 * log(1 - tau)^2 * log(1 - y)^3)) /
  ((y - 1)^3 * log(1 - mu)^6)


print(expandida_segunda)


simplificada_segunda_1 <- 
  (4 * log(1 - tau)^2 * log(1 - y) *
     (2 * log(1 - tau) * log(1 - y)^2 -
        log(1 - mu)^2 * (log(1 - y) - 1)) *
     (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2)) /
  ((1 - y) * (y - 1)^2 * log(1 - mu)^6) +
  (4 * log(1 - tau) *
     (2 * log(1 - tau) * log(1 - y)^2 -
        log(1 - mu)^2 * (log(1 - y) - 1)) *
     (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2)) /
  ((y - 1)^3 * log(1 - mu)^4) -
  (2 * log(1 - tau) *
     (log(1 - mu)^2 / (1 - y) -
        4 * log(1 - tau) * log(1 - y) / (1 - y)) *
     (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2)) /
  ((y - 1)^2 * log(1 - mu)^4)

print(simplificada_segunda_1)


simplificada_segunda_2 <- 
  (2 * log(1 - tau) * (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2)) /
  ((y - 1)^3 * log(1 - mu)^4) *
  (log(1 - mu)^2 - 4 * log(1 - tau) * log(1 - y) -
     2 * (2 * log(1 - tau) * log(1 - y)^2 -
            log(1 - mu)^2 * (log(1 - y) - 1)) *
     (1 - log(1 - tau) * log(1 - y) / log(1 - mu)^2))

print(simplificada_segunda_2)



#############################################

rm(list = ls())

mu <- 0.4
tau <- 0.5

pdf <- function(y) {
  2 * log(1 - tau) * log(1 - y) /
    ((1 - y) * log(1 - mu)^2) *
    (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2)
}

# Moda 
y0 <- 1 - exp(
  (log(1 - mu)^2 +
     sqrt(log(1 - mu)^4 - 8 * log(1 - tau) * log(1 - mu)^2)) /
    (4 * log(1 - tau))
)

pico <- optimize(pdf, interval = c(0, 1),
                 maximum = TRUE, tol = 1e-12)

h <- 0.00001
primeira <- (pdf(y0 + h) - pdf(y0 - h)) / (2 * h)
segunda <- (pdf(y0 + h) - 2 * pdf(y0) +
              pdf(y0 - h)) / h^2

print(c(moda_formula = y0,
        moda__R = pico$maximum,
        primeira_derivada = primeira,
        segunda_derivada = segunda), digits = 10)




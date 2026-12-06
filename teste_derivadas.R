tau <- 0.5
mu <- 0.4
y <- 0.25
eps <- 1e-5

t <- log(1 - y)
a <- log(1 - mu)
c_tau <- log(1 - tau)
h_t <- 2 * c_tau * t^2 - a^2 * (t - 1)

pdf_rur <- function(x) {
  2 * log(1 - tau) * log(1 - x) /
    ((1 - x) * log(1 - mu)^2) *
    (1 - tau)^(log(1 - x)^2 / log(1 - mu)^2)
}

# PRIMEIRA DERIVADA -------------------------------------------------------

d1_numerica <- (pdf_rur(y + eps) - pdf_rur(y - eps)) / (2 * eps)

d1_expandida <-
  -(2 * log(1 - tau) *
      (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2) *
      (2 * log(1 - tau) * log(1 - y)^2 -
         log(1 - mu)^2 * (log(1 - y) - 1))) /
  ((y - 1)^2 * log(1 - mu)^4)

d1_simplificada <-
  -(2 * log(1 - tau) * (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2)) /
  ((y - 1)^2 * log(1 - mu)^4) *
  (2 * log(1 - tau) * log(1 - y)^2 -
     log(1 - mu)^2 * (log(1 - y) - 1))

d1_tac <-
  -(2 * c_tau * (1 - tau)^((t / a)^2)) / ((y - 1)^2 * a^4) * h_t

print(c(
  numerica = d1_numerica,
  expandida = d1_expandida,
  simplificada = d1_simplificada,
  formula_tac = d1_tac
))

# SEGUNDA DERIVADA --------------------------------------------------------

d2_numerica <- (pdf_rur(y + eps) - 2 * pdf_rur(y) + pdf_rur(y - eps)) / eps^2

d2_expandida <-
  -(2 * log(1 - tau) *
      (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2) *
      (-6 * log(1 - mu)^2 * log(1 - tau) *
         (log(1 - y) - 1) * log(1 - y) +
         log(1 - mu)^4 * (2 * log(1 - y) - 3) +
         4 * log(1 - tau)^2 * log(1 - y)^3)) /
  ((y - 1)^3 * log(1 - mu)^6)

d2_simplificada_1 <-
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

d2_simplificada_2 <-
  (2 * log(1 - tau) * (1 - tau)^(log(1 - y)^2 / log(1 - mu)^2)) /
  ((y - 1)^3 * log(1 - mu)^4) *
  (log(1 - mu)^2 - 4 * log(1 - tau) * log(1 - y) +
     2 * (2 * log(1 - tau) * log(1 - y)^2 -
            log(1 - mu)^2 * (log(1 - y) - 1)) *
     (1 - log(1 - tau) * log(1 - y) / log(1 - mu)^2))

d2_tac <-
  (2 * c_tau * (1 - tau)^((t / a)^2)) / ((y - 1)^3 * a^4) *
  (a^2 - 4 * c_tau * t + 2 * h_t * (1 - c_tau * t / a^2))

print(c(
  numerica = d2_numerica,
  expandida = d2_expandida,
  simplificada_1 = d2_simplificada_1,
  simplificada_2 = d2_simplificada_2,
  formula_tac = d2_tac
))

# MODA E AVALIACAO EM y0 --------------------------------------------------

y0_log <- 1 - exp(
  (log(1 - mu)^2 +
     sqrt(log(1 - mu)^4 - 8 * log(1 - tau) * log(1 - mu)^2)) /
    (4 * log(1 - tau))
)

t0 <- (a^2 + sqrt(a^4 - 8 * c_tau * a^2)) / (4 * c_tau)
y0_tac <- 1 - exp(t0)
h_t0 <- 2 * c_tau * t0^2 - a^2 * t0 + a^2

pico <- optimize(pdf_rur, interval = c(0, 1), maximum = TRUE, tol = 1e-12)

d1_y0_num <- (pdf_rur(y0_tac + eps) - pdf_rur(y0_tac - eps)) / (2 * eps)
d2_y0_num <- (pdf_rur(y0_tac + eps) - 2 * pdf_rur(y0_tac) +
                pdf_rur(y0_tac - eps)) / eps^2

d2_y0_tac <-
  (2 * c_tau * (1 - tau)^((t0 / a)^2)) / ((y0_tac - 1)^3 * a^4) *
  (a^2 - 4 * c_tau * t0)

fator_t0 <- a^2 - 4 * c_tau * t0
fator_raiz <- -sqrt(a^4 - 8 * c_tau * a^2)

print(c(
  moda_log = y0_log,
  moda_tac = y0_tac,
  moda_R = pico$maximum,
  h_t0 = h_t0
), digits = 10)

print(c(
  d1_y0_num = d1_y0_num,
  d2_y0_num = d2_y0_num,
  d2_y0_tac = d2_y0_tac,
  fator_t0 = fator_t0,
  fator_raiz = fator_raiz
), digits = 10)

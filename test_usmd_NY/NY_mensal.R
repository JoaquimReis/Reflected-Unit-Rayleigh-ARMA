library(forecast)
library(BTSR)
library(nortest)

source("https://raw.githubusercontent.com/JoaquimReis/Reflected-Unit-Rayleigh-ARMA/main/FuncoesRUR.R")
source("https://raw.githubusercontent.com/JoaquimReis/Reflected-Unit-Rayleigh-ARMA/main/FitRUR.R")

# CONFIGURACAO ------------------------------------------------------------
usdm_NY <- "https://raw.githubusercontent.com/JoaquimReis/Reflected-Unit-Rayleigh-ARMA/main/test_usmd_NY/usdm_NY_none_area.csv"

proporcao_treino <- 0.8
tau <- 0.5
ligacao <- "logit"
usar_gradiente <- FALSE

# Ordens fixas
or_rur <- c(2L, 1L)
or_beta <- c(1L, 2L)
or_karma <- c(0L, 3L)
or_uwarma <- c(2L, 3L)
or_marma <- c(3L, 1L)
or_ularma <- c(2L, 2L)

h_curto <- 12L
horizontes <- c(1L, 2L, 3L, 6L, 12L)

# DADOS ------------------------------------------------
dados_sem <- read.csv(usdm_NY)
dados_sem$date <- as.Date(dados_sem$date)
dados_sem$none <- as.numeric(dados_sem$none)
dados_sem <- dados_sem[is.finite(dados_sem$none), ]
stopifnot(!anyNA(dados_sem$date), !is.unsorted(dados_sem$date))

dados_sem$ano_mes <- format(dados_sem$date, "%Y-%m")
dados <- aggregate(none ~ ano_mes, data = dados_sem, FUN = mean)
dados$n_semanas <- as.integer(table(dados_sem$ano_mes)[dados$ano_mes])
dados$date <- as.Date(paste0(dados$ano_mes, "-01"))
dados <- dados[order(dados$date), ]
row.names(dados) <- NULL

# Transformacao de fronteira
z <- dados$none
N <- length(z)
dados$y_rur <- (z * (N - 1) + 0.5) / N
y <- pmin(pmax(dados$y_rur, 1e-6), 1 - 1e-6)

n_treino <- round(N * proporcao_treino)
idx_treino <- seq_len(n_treino)
idx_teste <- seq.int(n_treino + 1L, N)

y_treino <- y[idx_treino]
y_teste <- y[idx_teste]
z_treino <- z[idx_treino]
z_teste <- z[idx_teste]
datas_treino <- dados$date[idx_treino]
datas_teste <- dados$date[idx_teste]
h_teste <- length(y_teste)

y_treino_ts <- ts(y_treino, start = c(2000, 1), frequency = 12)

print("Tamanho das amostras (meses)")
print(c(total = N, treino = n_treino, teste = h_teste))

print("Periodo das amostras")
print(data.frame(
  amostra = c("treino", "teste"),
  inicio = c(min(datas_treino), min(datas_teste)),
  fim = c(max(datas_treino), max(datas_teste))
), row.names = FALSE)

# COVARIAVEIS: SAZONALIDADE E SECAS DE NY ---------------------------------
mes <- as.integer(format(dados$date, "%m"))
seca_2001_2002 <- as.numeric(
  dados$date >= as.Date("2001-04-01") & dados$date <= as.Date("2002-10-31")
)
seca_2016_2017 <- as.numeric(
  dados$date >= as.Date("2016-06-01") & dados$date <= as.Date("2017-02-28")
)

X <- cbind(
  sin1 = sin(2 * pi * mes / 12),
  cos1 = cos(2 * pi * mes / 12),
  seca_2001_2002 = seca_2001_2002,
  seca_2016_2017 = seca_2016_2017
)

k_cov <- ncol(X)
X_treino <- as.matrix(X[idx_treino, , drop = FALSE])
X_teste <- as.matrix(X[idx_teste, , drop = FALSE])
X_teste_curto <- X_teste[seq_len(h_curto), , drop = FALSE]

print("Covariaveis usadas no modelo")
print(colnames(X))

resumo_descritivo <- function(v, z_orig, nome) {
  m <- mean(v)
  s <- sd(v)
  data.frame(
    amostra = nome, n = length(v),
    zeros = sum(z_orig == 0), uns = sum(z_orig == 1),
    pct_uns = 100 * mean(z_orig == 1),
    min = min(v), q1 = unname(quantile(v, 0.25)),
    mediana = median(v), media = m,
    q3 = unname(quantile(v, 0.75)), max = max(v),
    dp = s, cv = 100 * s / m,
    assimetria = mean(((v - m) / s)^3)
  )
}

descritivas <- rbind(
  resumo_descritivo(y, z, "Completa"),
  resumo_descritivo(y_treino, z_treino, "Treino"),
  resumo_descritivo(y_teste, z_teste, "Teste")
)
print("Estatisticas descritivas da serie mensal")
print(descritivas, row.names = FALSE, digits = 4)

# ROTINAS DE APOIO --------------------------------------------------------
lag_arg <- function(ordem) {
  if (ordem == 0L) NA else seq_len(ordem)
}

metricas <- function(pred, obs) {
  pred <- as.numeric(pred)
  obs <- as.numeric(obs)
  ok <- is.finite(pred) & is.finite(obs)
  obs_ok <- obs[ok]
  pred_ok <- pred[ok]
  data.frame(
    MAE = mean(abs(obs_ok - pred_ok)),
    RMSE = sqrt(mean((obs_ok - pred_ok)^2)),
    MAPE = mean(abs((obs_ok - pred_ok) / obs_ok)) * 100
  )
}

coefs_btsr <- function(fit, p, q, k) {
  b <- as.numeric(fit$coefficients)
  list(
    alpha = b[1L],
    beta = if (k == 0L) NULL else b[seq.int(2L, k + 1L)],
    phi = if (p == 0L) NULL else b[seq.int(k + 2L, k + p + 1L)],
    theta = if (q == 0L) NULL else b[seq.int(k + p + 2L, k + p + q + 1L)],
    nu = if (length(b) == k + p + q + 2L) b[k + p + q + 2L] else NULL
  )
}

forecast_btsr <- function(fit, h) {
  fc <- fit$forecast
  if (is.matrix(fc) || is.data.frame(fc)) {
    if ("mut" %in% colnames(fc)) return(as.numeric(fc[, "mut"])[seq_len(h)])
    return(as.numeric(fc[, 1L])[seq_len(h)])
  }
  as.numeric(fc)[seq_len(h)]
}

RURarma.extract <- function(yt, xreg, fit, ar, ma, tau = 0.5, link = "logit") {
  yt <- as.numeric(yt)
  xreg <- as.matrix(xreg)
  stats <- make.link(link)
  p <- ar
  q <- ma
  n_full <- length(yt)
  m <- max(p, q)

  alpha <- as.numeric(fit$alpha)
  beta <- as.numeric(fit$beta)
  phi <- if (p == 0L) numeric(0) else as.numeric(fit$phi)
  theta <- if (q == 0L) numeric(0) else as.numeric(fit$theta)

  y_link <- stats$linkfun(yt)
  xb <- as.numeric(xreg %*% beta)
  eta <- rep(NA_real_, n_full)
  fitted <- rep(NA_real_, n_full)
  erro <- rep(0, n_full)

  for (t in (m + 1L):n_full) {
    ar_p <- if (p > 0L) sum(phi * (y_link[t - seq_len(p)] - xb[t - seq_len(p)])) else 0
    ma_p <- if (q > 0L) sum(theta * erro[t - seq_len(q)]) else 0
    eta[t] <- alpha + xb[t] + ar_p + ma_p
    fitted[t] <- stats$linkinv(eta[t])
    erro[t] <- y_link[t] - eta[t]
  }

  list(
    mut = fitted,
    eta = eta,
    error = erro,
    residuals = qnorm(pRUR(yt[(m + 1L):n_full], fitted[(m + 1L):n_full], tau = tau))
  )
}

rolling_multipassos <- function(alpha, beta, phi, theta, p, q, y_all, X_all, n_tr, hs, link = "logit") {
  g <- make.link(link)
  n_tot <- length(y_all)
  m <- max(p, q)
  y_lnk <- g$linkfun(y_all)
  xb <- as.numeric(X_all %*% beta)
  phi_v <- if (is.null(phi)) numeric(0) else as.numeric(phi)
  theta_v <- if (is.null(theta)) numeric(0) else as.numeric(theta)

  eta <- rep(NA_real_, n_tot)
  erro <- rep(0, n_tot)
  for (t in (m + 1L):n_tot) {
    ar_p <- if (p > 0L) sum(phi_v * (y_lnk[t - seq_len(p)] - xb[t - seq_len(p)])) else 0
    ma_p <- if (q > 0L) sum(theta_v * erro[t - seq_len(q)]) else 0
    eta[t] <- alpha + xb[t] + ar_p + ma_p
    erro[t] <- y_lnk[t] - eta[t]
  }

  out <- list()
  for (h_cur in hs) {
    n_orig <- n_tot - h_cur - n_tr + 1L
    prev_h <- numeric(n_orig)
    obs_h <- numeric(n_orig)
    for (k_i in seq_len(n_orig)) {
      t0 <- n_tr + k_i - 1L
      y_buf <- y_lnk[seq_len(t0)]
      e_buf <- erro[seq_len(t0)]
      for (s in seq_len(h_cur)) {
        tc <- t0 + s
        ar_p <- if (p > 0L) sum(phi_v * (y_buf[tc - seq_len(p)] - xb[tc - seq_len(p)])) else 0
        ma_p <- if (q > 0L) sum(theta_v * e_buf[tc - seq_len(q)]) else 0
        eta_s <- alpha + xb[tc] + ar_p + ma_p
        y_buf <- c(y_buf, eta_s)
        e_buf <- c(e_buf, 0)
      }
      prev_h[k_i] <- g$linkinv(tail(y_buf, 1L))
      obs_h[k_i] <- y_all[t0 + h_cur]
    }
    m_h <- metricas(prev_h, obs_h)
    out[[as.character(h_cur)]] <- data.frame(h = h_cur, MAE = m_h$MAE, RMSE = m_h$RMSE)
  }
  do.call(rbind, out)
}

# BUSCA AUTOMATICA DE ORDENS POR AIC ) ---------------------------
# eh_estacionario <- function(phi) {
#   if (length(phi) == 0L) return(TRUE)
#   if (any(!is.finite(phi))) return(FALSE)
#   all(Mod(polyroot(c(1, -phi))) > 1)
# }
# eh_invertivel <- function(theta) {
#   if (length(theta) == 0L) return(TRUE)
#   if (any(!is.finite(theta))) return(FALSE)
#   all(Mod(polyroot(c(1, theta))) > 1)
# }
#
# p_max <- 3L
# q_max <- 3L
# exigir_est_inv <- TRUE
# grade <- expand.grid(p = 0:p_max, q = 0:q_max)
# grade <- grade[!(grade$p == 0L & grade$q == 0L), ]
# nomes_sel <- c("RUR", "Beta", "Kumaraswamy", "Unit-Weibull", "Matsuoka", "Unit-Lindley")
# busca_aic <- list()
# melhores_ord <- list()
#
# for (nm in nomes_sel) {
#   print(paste("Buscando ordem por AIC:", nm))
#   melhor_aic <- Inf
#   melhor_pq <- c(NA_integer_, NA_integer_)
#   for (gi in seq_len(nrow(grade))) {
#     p <- grade$p[gi]
#     q <- grade$q[gi]
#     if (nm == "RUR") {
#       ft <- try(suppressWarnings(RURarma.fit(
#         y_treino_ts, ar = lag_arg(p), ma = lag_arg(q),
#         tau = tau, link = ligacao, h = h_teste,
#         X = X_treino, X_hat = X_teste, use_gradient = usar_gradiente
#       )), silent = TRUE)
#       if (inherits(ft, "try-error") || !isTRUE(ft$conv == 0)) next
#       if (any(!is.finite(ft$stderror)) || !is.finite(ft$aic)) next
#       ph_c <- if (p == 0L) numeric(0) else as.numeric(ft$phi)
#       th_c <- if (q == 0L) numeric(0) else as.numeric(ft$theta)
#       aic_c <- ft$aic
#       bic_c <- ft$bic
#     } else {
#       args <- list(
#         yt = y_treino, xreg = X_treino, xnew = X_teste,
#         p = p, d = FALSE, q = q, nnew = h_teste,
#         info = TRUE, report = FALSE, linkg = ligacao
#       )
#       ft <- try(suppressWarnings(switch(
#         nm,
#         Beta = do.call(BARFIMA.fit, args),
#         Kumaraswamy = do.call(KARFIMA.fit, c(args, list(rho = tau))),
#         `Unit-Weibull` = do.call(UWARFIMA.fit, c(args, list(rho = tau))),
#         Matsuoka = do.call(MARFIMA.fit, args),
#         `Unit-Lindley` = do.call(ULARFIMA.fit, args)
#       )), silent = TRUE)
#       if (inherits(ft, "try-error") || !isTRUE(ft$convergence == 0)) next
#       sm <- try(suppressWarnings(summary(ft)), silent = TRUE)
#       if (inherits(sm, "try-error") || any(!is.finite(sm$coefficients[, "Std. Error"]))) next
#       if (!is.finite(sm$aic)) next
#       bc <- coefs_btsr(ft, p, q, k_cov)
#       ph_c <- if (is.null(bc$phi)) numeric(0) else bc$phi
#       th_c <- if (is.null(bc$theta)) numeric(0) else bc$theta
#       aic_c <- sm$aic
#       bic_c <- sm$bic
#     }
#     est_ok <- eh_estacionario(ph_c)
#     inv_ok <- eh_invertivel(th_c)
#     busca_aic[[length(busca_aic) + 1L]] <- data.frame(
#       modelo = nm, p = p, q = q,
#       estacionario = est_ok, invertivel = inv_ok,
#       AIC = aic_c, BIC = bic_c
#     )
#     if (exigir_est_inv && (!est_ok || !inv_ok)) next
#     if (aic_c < melhor_aic) {
#       melhor_aic <- aic_c
#       melhor_pq <- c(p, q)
#     }
#   }
#   if (anyNA(melhor_pq)) stop("Nenhuma ordem valida convergiu para: ", nm)
#   melhores_ord[[nm]] <- melhor_pq
# }
#
# busca_aic <- do.call(rbind, busca_aic)
# print(busca_aic, row.names = FALSE, digits = 4)
# or_rur <- melhores_ord[["RUR"]]
# or_beta <- melhores_ord[["Beta"]]
# or_karma <- melhores_ord[["Kumaraswamy"]]
# or_uwarma <- melhores_ord[["Unit-Weibull"]]
# or_marma <- melhores_ord[["Matsuoka"]]
# or_ularma <- melhores_ord[["Unit-Lindley"]]

# AJUSTE DOS MODELOS ------------------------------------------------------
ordens <- data.frame(
  modelo = c("RUR", "Beta", "Kumaraswamy", "Unit-Weibull", "Matsuoka", "Unit-Lindley"),
  p = c(or_rur[1L], or_beta[1L], or_karma[1L], or_uwarma[1L], or_marma[1L], or_ularma[1L]),
  q = c(or_rur[2L], or_beta[2L], or_karma[2L], or_uwarma[2L], or_marma[2L], or_ularma[2L]),
  stringsAsFactors = FALSE
)
ordens$ordem <- paste0("(", ordens$p, ",", ordens$q, ")")
print("Ordens usadas nos ajustes")
print(ordens, row.names = FALSE)

fit_rur <- RURarma.fit(
  y_treino_ts,
  ar = lag_arg(or_rur[1L]), ma = lag_arg(or_rur[2L]),
  tau = tau, link = ligacao, h = h_teste,
  X = X_treino, X_hat = X_teste, use_gradient = usar_gradiente
)
if (!isTRUE(fit_rur$conv == 0)) stop("RUR-ARMA nao convergiu.")

coef_rur <- fit_rur$model
linhas_beta <- grep("^beta", rownames(coef_rur))
if (length(linhas_beta) == k_cov) rownames(coef_rur)[linhas_beta] <- colnames(X)

print("Coeficientes da RUR-ARMA mensal")
print(round(coef_rur, 4))
print(round(c(logLik = fit_rur$loglik, AIC = fit_rur$aic, BIC = fit_rur$bic), 4))

# Origem fixa curta (h = 12 meses) para a RUR-ARMA
fit_rur_h12 <- RURarma.fit(
  y_treino_ts,
  ar = lag_arg(or_rur[1L]), ma = lag_arg(or_rur[2L]),
  tau = tau, link = ligacao, h = h_curto,
  X = X_treino, X_hat = X_teste_curto, use_gradient = usar_gradiente
)

fit_beta <- BARFIMA.fit(
  yt = y_treino, xreg = X_treino, xnew = X_teste,
  p = or_beta[1L], d = FALSE, q = or_beta[2L],
  nnew = h_teste, info = TRUE, report = FALSE, linkg = ligacao
)
fit_karma <- KARFIMA.fit(
  yt = y_treino, xreg = X_treino, xnew = X_teste,
  p = or_karma[1L], d = FALSE, q = or_karma[2L],
  nnew = h_teste, info = TRUE, report = FALSE, linkg = ligacao, rho = tau
)
fit_uwarma <- UWARFIMA.fit(
  yt = y_treino, xreg = X_treino, xnew = X_teste,
  p = or_uwarma[1L], d = FALSE, q = or_uwarma[2L],
  nnew = h_teste, info = TRUE, report = FALSE, linkg = ligacao, rho = tau
)
fit_marma <- MARFIMA.fit(
  yt = y_treino, xreg = X_treino, xnew = X_teste,
  p = or_marma[1L], d = FALSE, q = or_marma[2L],
  nnew = h_teste, info = TRUE, report = FALSE, linkg = ligacao
)
fit_ularma <- ULARFIMA.fit(
  yt = y_treino, xreg = X_treino, xnew = X_teste,
  p = or_ularma[1L], d = FALSE, q = or_ularma[2L],
  nnew = h_teste, info = TRUE, report = FALSE, linkg = ligacao
)

ajustes <- list(
  RUR = fit_rur,
  Beta = fit_beta,
  Kumaraswamy = fit_karma,
  `Unit-Weibull` = fit_uwarma,
  Matsuoka = fit_marma,
  `Unit-Lindley` = fit_ularma
)
for (nm in setdiff(names(ajustes), "RUR")) {
  if (!isTRUE(ajustes[[nm]]$convergence == 0)) stop("BTSR nao convergiu: ", nm)
}

sumarios <- lapply(ajustes[setdiff(names(ajustes), "RUR")], summary)

# Tabela estimativas 6 modelos
estimativas <- list()
for (i in seq_len(nrow(ordens))) {
  spec <- ordens[i, ]
  nm <- spec$modelo
  if (nm == "RUR") {
    tab <- coef_rur
    estimativas[[nm]] <- data.frame(
      modelo = nm, parametro = rownames(tab),
      estimativa = as.numeric(tab[, "Estimate"]),
      ep = as.numeric(tab[, "Std. Error"]),
      p_valor = as.numeric(tab[, "Pr(>|z|)"])
    )
  } else {
    tab <- sumarios[[nm]]$coefficients
    tem_nu <- nrow(tab) == (1L + k_cov + spec$p + spec$q + 1L)
    nomes_par <- c(
      "alpha", colnames(X),
      if (spec$p > 0L) paste0("phi", seq_len(spec$p)),
      if (spec$q > 0L) paste0("theta", seq_len(spec$q)),
      if (tem_nu) "nu"
    )
    estimativas[[nm]] <- data.frame(
      modelo = nm, parametro = nomes_par,
      estimativa = as.numeric(tab[, "Estimate"]),
      ep = as.numeric(tab[, "Std. Error"]),
      p_valor = as.numeric(tab[, "Pr(>|t|)"])
    )
  }
}
estimativas <- do.call(rbind, estimativas)
row.names(estimativas) <- NULL

# ARIMA classico (sem sazonalidade) e SARIMA (frequencia 12)
fit_arima <- forecast::auto.arima(y_treino_ts, allowdrift = FALSE, seasonal = FALSE)
fit_sarima <- forecast::auto.arima(y_treino_ts, allowdrift = FALSE, seasonal = TRUE)
ajustes[["ARIMA"]] <- fit_arima
ajustes[["SARIMA"]] <- fit_sarima

# DIAGNOSTICO DE RESIDUOS -------------------------------------------------
diagnosticos <- list()
residuos_lista <- list()

for (i in seq_len(nrow(ordens))) {
  spec <- ordens[i, ]
  nm <- spec$modelo
  fit <- ajustes[[nm]]
  m <- max(spec$p, spec$q)
  idx <- (m + 1L):n_treino
  tipo_res <- "quantilico"

  if (nm == "RUR") {
    res <- as.numeric(fit$residuals)
  } else {
    mu <- as.numeric(fit$fitted.values)[idx]
    yt <- y_treino[idx]
    b <- coefs_btsr(fit, spec$p, spec$q, k_cov)
    if (nm == "Beta") {
      u <- pbeta(yt, mu * b$nu, (1 - mu) * b$nu)
      res <- qnorm(pmin(pmax(u, 1e-12), 1 - 1e-12))
    } else if (nm == "Kumaraswamy") {
      u <- 1 - (1 - yt^b$nu)^(log(1 - tau) / log(1 - mu^b$nu))
      res <- qnorm(pmin(pmax(u, 1e-12), 1 - 1e-12))
    } else if (nm == "Unit-Weibull") {
      u <- tau^((log(yt) / log(mu))^b$nu)
      res <- qnorm(pmin(pmax(u, 1e-12), 1 - 1e-12))
    } else if (nm == "Unit-Lindley") {
      th <- (1 - mu) / mu
      u <- 1 - (1 + (th / (1 + th)) * (yt / (1 - yt))) * exp(-th * yt / (1 - yt))
      res <- qnorm(pmin(pmax(u, 1e-12), 1 - 1e-12))
    } else {
      # BTSR nao exporta a cdf de Matsuoka; usa residuo retornado pelo ajuste
      res <- as.numeric(fit$residuals)[idx]
      tipo_res <- "btsr"
    }
  }

  res <- res[is.finite(res)]
  residuos_lista[[nm]] <- res
  gl <- spec$p + spec$q
  ks_p <- if (tipo_res == "quantilico") {
    suppressWarnings(ks.test(res, "pnorm", mean = 0, sd = 1)$p.value)
  } else {
    suppressWarnings(ks.test(res, "pnorm", mean = mean(res), sd = sd(res))$p.value)
  }

  diagnosticos[[nm]] <- data.frame(
    modelo = nm, ordem = spec$ordem, tipo = tipo_res, n = length(res),
    media = mean(res), dp = sd(res),
    LB10 = Box.test(res, lag = 10, type = "Ljung-Box", fitdf = min(gl, 9L))$p.value,
    LB12 = Box.test(res, lag = 12, type = "Ljung-Box", fitdf = min(gl, 11L))$p.value,
    LB20 = Box.test(res, lag = 20, type = "Ljung-Box", fitdf = min(gl, 19L))$p.value,
    LB24 = Box.test(res, lag = 24, type = "Ljung-Box", fitdf = min(gl, 23L))$p.value,
    SW = shapiro.test(res)$p.value,
    AD = nortest::ad.test(res)$p.value,
    KS = ks_p
  )
}

for (nm_a in c("ARIMA", "SARIMA")) {
  fa <- ajustes[[nm_a]]
  ra <- as.numeric(residuals(fa))
  gl_a <- sum(fa$arma[c(1L, 2L, 3L, 4L)])
  ord_a <- forecast::arimaorder(fa)
  ord_txt <- if (length(ord_a) == 3L) {
    paste0("(", paste(ord_a, collapse = ","), ")")
  } else {
    paste0("(", paste(ord_a[1:3], collapse = ","), ")(",
           paste(ord_a[4:6], collapse = ","), ")[", ord_a[7L], "]")
  }
  diagnosticos[[nm_a]] <- data.frame(
    modelo = nm_a, ordem = ord_txt, tipo = "inovacao", n = length(ra),
    media = mean(ra), dp = sd(ra),
    LB10 = Box.test(ra, lag = 10, type = "Ljung-Box", fitdf = min(gl_a, 9L))$p.value,
    LB12 = Box.test(ra, lag = 12, type = "Ljung-Box", fitdf = min(gl_a, 11L))$p.value,
    LB20 = Box.test(ra, lag = 20, type = "Ljung-Box", fitdf = min(gl_a, 19L))$p.value,
    LB24 = Box.test(ra, lag = 24, type = "Ljung-Box", fitdf = min(gl_a, 23L))$p.value,
    SW = shapiro.test(ra)$p.value,
    AD = nortest::ad.test(ra)$p.value,
    KS = suppressWarnings(ks.test(ra, "pnorm", mean = mean(ra), sd = sd(ra))$p.value)
  )
}

diagnosticos <- do.call(rbind, diagnosticos)
row.names(diagnosticos) <- NULL
print("Diagnostico de residuos (p-valores)")
print(diagnosticos, row.names = FALSE, digits = 4)

# PREVISAO: ORIGEM FIXA E ROLLING (EXTRACT) -------------------------------
rur_out <- RURarma.extract(
  yt = y, xreg = X, fit = fit_rur,
  ar = or_rur[1L], ma = or_rur[2L], tau = tau, link = ligacao
)
beta_out <- BARFIMA.extract(
  yt = y, xreg = X, linkg = ligacao,
  coefs = coefs_btsr(fit_beta, or_beta[1L], or_beta[2L], k_cov)
)
karma_out <- KARFIMA.extract(
  yt = y, xreg = X, linkg = ligacao, rho = tau,
  coefs = coefs_btsr(fit_karma, or_karma[1L], or_karma[2L], k_cov)
)
uwarma_out <- UWARFIMA.extract(
  yt = y, xreg = X, linkg = ligacao, rho = tau,
  coefs = coefs_btsr(fit_uwarma, or_uwarma[1L], or_uwarma[2L], k_cov)
)
marma_out <- MARFIMA.extract(
  yt = y, xreg = X, linkg = ligacao,
  coefs = coefs_btsr(fit_marma, or_marma[1L], or_marma[2L], k_cov)
)
ularma_out <- ULARFIMA.extract(
  yt = y, xreg = X, linkg = ligacao,
  coefs = coefs_btsr(fit_ularma, or_ularma[1L], or_ularma[2L], k_cov)
)

curvas_1passo <- list(
  RUR = as.numeric(rur_out$mut),
  Beta = as.numeric(beta_out$mut),
  Kumaraswamy = as.numeric(karma_out$mut),
  `Unit-Weibull` = as.numeric(uwarma_out$mut),
  Matsuoka = as.numeric(marma_out$mut),
  `Unit-Lindley` = as.numeric(ularma_out$mut)
)

# Previsao rolling multi-passos para ARIMA e SARIMA (parametros fixos no treino)
h_max <- max(horizontes)
prev_arima_mat <- list()
for (nm_a in c("ARIMA", "SARIMA")) {
  fa <- ajustes[[nm_a]]
  mat_p <- matrix(NA_real_, nrow = h_teste, ncol = h_max)
  for (k_i in seq_len(h_teste)) {
    t0 <- n_treino + k_i - 1L
    y_sub <- ts(y[seq_len(t0)], start = c(2000, 1), frequency = 12)
    att <- forecast::Arima(y_sub, model = fa)
    mat_p[k_i, ] <- as.numeric(forecast::forecast(att, h = h_max)$mean)
  }
  prev_arima_mat[[nm_a]] <- mat_p
}

# Tabela 1: AIC, BIC e previsao rolling 1 passo a frente (extract)
comparacao_rolling <- rbind(
  cbind(modelo = "RUR", ordem = ordens$ordem[1L],
        AIC = fit_rur$aic, BIC = fit_rur$bic,
        metricas(curvas_1passo[["RUR"]][idx_teste], y_teste)),
  cbind(modelo = "Beta", ordem = ordens$ordem[2L],
        AIC = sumarios[["Beta"]]$aic, BIC = sumarios[["Beta"]]$bic,
        metricas(curvas_1passo[["Beta"]][idx_teste], y_teste)),
  cbind(modelo = "Kumaraswamy", ordem = ordens$ordem[3L],
        AIC = sumarios[["Kumaraswamy"]]$aic, BIC = sumarios[["Kumaraswamy"]]$bic,
        metricas(curvas_1passo[["Kumaraswamy"]][idx_teste], y_teste)),
  cbind(modelo = "Unit-Weibull", ordem = ordens$ordem[4L],
        AIC = sumarios[["Unit-Weibull"]]$aic, BIC = sumarios[["Unit-Weibull"]]$bic,
        metricas(curvas_1passo[["Unit-Weibull"]][idx_teste], y_teste)),
  cbind(modelo = "Matsuoka", ordem = ordens$ordem[5L],
        AIC = sumarios[["Matsuoka"]]$aic, BIC = sumarios[["Matsuoka"]]$bic,
        metricas(curvas_1passo[["Matsuoka"]][idx_teste], y_teste)),
  cbind(modelo = "Unit-Lindley", ordem = ordens$ordem[6L],
        AIC = sumarios[["Unit-Lindley"]]$aic, BIC = sumarios[["Unit-Lindley"]]$bic,
        metricas(curvas_1passo[["Unit-Lindley"]][idx_teste], y_teste)),
  cbind(modelo = "ARIMA", ordem = diagnosticos$ordem[diagnosticos$modelo == "ARIMA"],
        AIC = AIC(fit_arima), BIC = BIC(fit_arima),
        metricas(prev_arima_mat[["ARIMA"]][, 1L], y_teste)),
  cbind(modelo = "SARIMA", ordem = diagnosticos$ordem[diagnosticos$modelo == "SARIMA"],
        AIC = AIC(fit_sarima), BIC = BIC(fit_sarima),
        metricas(prev_arima_mat[["SARIMA"]][, 1L], y_teste))
)
rur_mae <- comparacao_rolling$MAE[comparacao_rolling$modelo == "RUR"]
rur_rmse <- comparacao_rolling$RMSE[comparacao_rolling$modelo == "RUR"]
comparacao_rolling$PD_MAE <- 100 * (comparacao_rolling$MAE - rur_mae) / rur_mae
comparacao_rolling$PD_RMSE <- 100 * (comparacao_rolling$RMSE - rur_rmse) / rur_rmse

print("AIC, BIC e metricas rolling 1 passo a frente (teste)")
print(comparacao_rolling, row.names = FALSE, digits = 4)

# Tabela 2: origem fixa para todo o teste (h = h_teste)
resultado_origem_fixa <- rbind(
  metricas(fit_rur$forecast, y_teste),
  metricas(forecast_btsr(fit_beta, h_teste), y_teste),
  metricas(forecast_btsr(fit_karma, h_teste), y_teste),
  metricas(forecast_btsr(fit_uwarma, h_teste), y_teste),
  metricas(forecast_btsr(fit_marma, h_teste), y_teste),
  metricas(forecast_btsr(fit_ularma, h_teste), y_teste),
  metricas(forecast::forecast(fit_arima, h = h_teste)$mean, y_teste),
  metricas(forecast::forecast(fit_sarima, h = h_teste)$mean, y_teste)
)
row.names(resultado_origem_fixa) <- c(
  "RUR", "Beta", "Kumaraswamy", "Unit-Weibull", "Matsuoka", "Unit-Lindley", "ARIMA", "SARIMA"
)
print("Metricas fora da amostra - origem fixa para todo o teste")
print(round(resultado_origem_fixa, 4))

resultado_origem_fixa_h12 <- metricas(fit_rur_h12$forecast, y_teste[seq_len(h_curto)])
row.names(resultado_origem_fixa_h12) <- "RUR"
print("Metricas fora da amostra - RUR origem fixa h = 12 meses")
print(round(resultado_origem_fixa_h12, 4))

# Tabela 3: rolling multi-passos (h = 1, 2, 3, 6, 12 meses)
multipassos <- list()
for (i in seq_len(nrow(ordens))) {
  spec <- ordens[i, ]
  nm <- spec$modelo
  if (nm == "RUR") {
    ph_v <- if (spec$p == 0L) numeric(0) else as.numeric(fit_rur$phi)
    th_v <- if (spec$q == 0L) numeric(0) else as.numeric(fit_rur$theta)
    mp <- rolling_multipassos(
      as.numeric(fit_rur$alpha), as.numeric(fit_rur$beta), ph_v, th_v,
      spec$p, spec$q, y, X, n_treino, horizontes, link = ligacao
    )
  } else {
    b <- coefs_btsr(ajustes[[nm]], spec$p, spec$q, k_cov)
    mp <- rolling_multipassos(
      b$alpha, b$beta, b$phi, b$theta,
      spec$p, spec$q, y, X, n_treino, horizontes, link = ligacao
    )
  }
  multipassos[[nm]] <- cbind(modelo = nm, mp)
}
for (nm_a in c("ARIMA", "SARIMA")) {
  mat_p <- prev_arima_mat[[nm_a]]
  linhas_a <- lapply(horizontes, function(h_cur) {
    n_orig <- N - h_cur - n_treino + 1L
    mh <- metricas(mat_p[seq_len(n_orig), h_cur], y[(n_treino + h_cur):N])
    data.frame(modelo = nm_a, h = h_cur, MAE = mh$MAE, RMSE = mh$RMSE)
  })
  multipassos[[nm_a]] <- do.call(rbind, linhas_a)
}
multipassos <- do.call(rbind, multipassos)
row.names(multipassos) <- NULL

tabela_multi_mae <- reshape(multipassos[, c("modelo", "h", "MAE")],
                            idvar = "modelo", timevar = "h", direction = "wide")
tabela_multi_rmse <- reshape(multipassos[, c("modelo", "h", "RMSE")],
                             idvar = "modelo", timevar = "h", direction = "wide")
print("Rolling multi-passos - MAE")
print(tabela_multi_mae, row.names = FALSE, digits = 4)
print("Rolling multi-passos - RMSE")
print(tabela_multi_rmse, row.names = FALSE, digits = 4)

# GRAFICOS ----------------------------------------------------------------
# 1) Diferenca percentual (PD%)
pd_df <- comparacao_rolling[comparacao_rolling$modelo %in%
                              c("Beta", "Kumaraswamy", "Unit-Weibull", "Matsuoka", "Unit-Lindley"), ]
pd_df <- pd_df[order(pd_df$PD_MAE), ]
mat_pd <- cbind(MAE = pd_df$PD_MAE, RMSE = pd_df$PD_RMSE)
cores <- c("#1B4F72", "#2E86C1", "#5DADE2", "#85C1E9", "#D6EAF8")
amp_pd <- max(mat_pd) - min(0, min(mat_pd))
ymin_pd <- if (min(mat_pd) < 0) min(mat_pd) - 0.16 * amp_pd else 0
ymax_pd <- max(0, max(mat_pd)) + 0.16 * amp_pd

par(mar = c(5.8, 4.4, 2.2, 0.8), mgp = c(2.4, 0.65, 0), tcl = -0.25,
    las = 1, bty = "l", family = "sans", cex.axis = 0.85, cex.lab = 0.95)
bp <- barplot(mat_pd, beside = TRUE, col = cores, border = "#222222",
              ylim = c(ymin_pd, ymax_pd), ylab = "Percentage difference (%)",
              names.arg = c("MAE", "RMSE"),
              main = "NY monthly: PD% vs RUR-ARMA")
abline(h = 0, col = "#333333", lwd = 0.9)
for (j in 1:2) {
  for (i in seq_len(nrow(mat_pd))) {
    pos_y <- mat_pd[i, j] + ifelse(mat_pd[i, j] >= 0, 1, -1) * (ymax_pd - ymin_pd) * 0.03
    text(bp[i, j], pos_y, sprintf("%.1f%%", mat_pd[i, j]),
         cex = 0.78, adj = c(0.5, ifelse(mat_pd[i, j] >= 0, 0, 1)), xpd = TRUE)
  }
}
legend("bottom", inset = c(0, -0.22), xpd = TRUE, horiz = TRUE,
       legend = paste0(pd_df$modelo, pd_df$ordem), fill = cores, border = "#222222",
       bty = "n", cex = 0.78)

# 2) Serie mensal observada vs RUR e KARMA
melhor_conc <- pd_df$modelo[1L]
ord_rur_txt <- ordens$ordem[ordens$modelo == "RUR"]
ord_conc_txt <- ordens$ordem[ordens$modelo == melhor_conc]
idx_jan <- which(dados$date >= as.Date("2015-01-01"))
datas_jan <- dados$date[idx_jan]
corte <- dados$date[n_treino]
anos_eixo <- seq(as.Date("2015-01-01"), as.Date("2026-01-01"), by = "year")

par(mar = c(5.8, 4.2, 1.5, 0.8), mgp = c(2.4, 0.65, 0), tcl = -0.25,
    las = 1, bty = "l", family = "sans", cex.axis = 0.85, cex.lab = 0.95)
plot(datas_jan, y[idx_jan], type = "l", col = "black", lwd = 1.2,
     ylim = c(0, 1.07), xlab = "Year", ylab = "Monthly mean proportion without drought",
     xaxt = "n", yaxt = "n")
axis.Date(1, at = anos_eixo, format = "%Y")
axis(2, at = seq(0, 1, 0.25), labels = sprintf("%.2f", seq(0, 1, 0.25)))
lines(datas_jan, curvas_1passo[["RUR"]][idx_jan], col = "#1F77B4", lwd = 1.3, lty = 2)
lines(datas_jan, curvas_1passo[[melhor_conc]][idx_jan], col = "#D62728", lwd = 1.15, lty = 3)
abline(v = corte, col = "#444444", lty = 4, lwd = 1.3)
text(corte - 40, 1.05, "Training", adj = c(1, 1), cex = 0.85, font = 2)
text(corte + 40, 1.05, "Testing", adj = c(0, 1), cex = 0.85, font = 2)
legend("bottom", inset = c(0, -0.22), xpd = TRUE, horiz = TRUE,
       legend = c("Observed",
                  paste0("RUR-ARMA", ord_rur_txt),
                  paste0(melhor_conc, ord_conc_txt)),
       col = c("black", "#1F77B4", "#D62728"),
       lty = c(1, 2, 3), lwd = c(1.2, 1.3, 1.15), bty = "n", cex = 0.83)

# 3) Diagnostico
res_rur <- residuos_lista[["RUR"]]
m_rur <- max(or_rur)
par(mfrow = c(2, 2), mar = c(3.8, 4.0, 2.6, 1.0), mgp = c(2.2, 0.65, 0),
    las = 1, bty = "l")
plot(dados$date[(m_rur + 1L):n_treino], res_rur, type = "l", col = "#1F77B4",
     xlab = "Year", ylab = "Quantile residual", main = "")
title(main = paste0("RUR-ARMA", ord_rur_txt, " residuals"), line = 0.9)
abline(h = c(-2, 0, 2), col = c("#888888", "black", "#888888"), lty = c(2, 1, 2))

hist(res_rur, breaks = 22, freq = FALSE, col = "#AED6F1", border = "#1B4F72",
     xlab = "Residual", main = "")
title(main = "Histogram vs N(0,1)", line = 0.9)
curve(dnorm(x), add = TRUE, col = "#C0392B", lwd = 1.6)

qqnorm(res_rur, pch = 16, cex = 0.65, col = "#1F77B4", main = "")
title(main = "Normal QQ-Plot", line = 0.9)
qqline(res_rur, col = "#C0392B", lwd = 1.5)

acf(res_rur, lag.max = 24, main = "")
title(main = "Residual ACF", line = 0.9)
par(mfrow = c(1, 1))


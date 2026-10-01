library(ggplot2)
library(BTSR)
library(tseries)
library(nortest)

source('https://raw.githubusercontent.com/JoaquimReis/Reflected-Unit-Rayleigh-ARMA/main/FuncoesRUR.R')
source('https://raw.githubusercontent.com/JoaquimReis/Reflected-Unit-Rayleigh-ARMA/main/FitRUR.R')

dados <- read.csv(
  'vancouver_nuvens.csv',
  stringsAsFactors = FALSE
)

dados$date <- as.Date(dados$date)

print(head(dados))
str(dados)
print(nrow(dados))
print(range(dados$date))
print(summary(dados$y))

n <- sum(dados$date < as.Date('2025-01-01'))

datatrain <- dados[1:n, ]
colnames(datatrain) <- paste0(colnames(datatrain), '_train')

datatest <- dados[(n + 1):nrow(dados), ]
colnames(datatest) <- paste0(colnames(datatest), '_test')

y_train <- datatrain$y_train
y_test <- datatest$y_test
date_train <- datatrain$date_train
date_test <- datatest$date_test

print(data.frame(
  conjunto = c('treino', 'teste'),
  n = c(length(y_train), length(y_test)),
  inicio = c(min(date_train), min(date_test)),
  fim = c(max(date_train), max(date_test))
))

tempo <- as.numeric(dados$date - dados$date[1]) / 365.25

X <- cbind(
  seno_anual = sin(2 * pi * tempo),
  cosseno_anual = cos(2 * pi * tempo)
)

X_train <- X[1:n, , drop = FALSE]

truncation <- round(12 * (n / 100)^.25)

adf.level <- tseries::adf.test(y_train, k = truncation)
adf.diff <- tseries::adf.test(diff(y_train), k = truncation)
kpss.level <- tseries::kpss.test(y_train, lshort = FALSE)
kpss.diff <- tseries::kpss.test(diff(y_train), lshort = FALSE)

table.stationarity <- data.frame(
  serie = c('Nivel', 'Primeira diferenca'),
  ADF = c(adf.level$statistic, adf.diff$statistic),
  p_ADF = c(adf.level$p.value, adf.diff$p.value),
  KPSS = c(kpss.level$statistic, kpss.diff$statistic),
  p_KPSS = c(kpss.level$p.value, kpss.diff$p.value)
)

print(table.stationarity, row.names = FALSE)

par(mfrow = c(2, 2))
acf(y_train, main = 'ACF - serie em nivel')
pacf(y_train, main = 'PACF - serie em nivel')
acf(diff(y_train), main = 'ACF - primeira diferenca')
pacf(diff(y_train), main = 'PACF - primeira diferenca')
par(mfrow = c(1, 1))

print(
  ggplot(dados, aes(date, y)) +
    geom_line(linewidth = .45) +
    geom_vline(
      xintercept = as.numeric(date_test[1]),
      linetype = 2,
      color = 'red3'
    ) +
    labs(
      x = 'Data',
      y = 'Fracao de cobertura de nuvens'
    ) +
    theme_bw()
)

########################################
# Ajustes

orrur <- c(1, 1)
orbarma <- c(1, 1)
orkarma <- c(1, 1)
oruwarma <- c(1, 1)

q <- .5
m <- 3

stopifnot(
  all(c(orrur, orbarma, orkarma, oruwarma) %in% 0:m)
)

inicio_rur <- m - max(orrur) + 1

rurarma <- RURarma.fit(
  ts(y_train[inicio_rur:n]),
  ar = if (orrur[1] == 0) NA else seq_len(orrur[1]),
  ma = if (orrur[2] == 0) NA else seq_len(orrur[2]),
  tau = q,
  link = 'logit',
  h = 0,
  X = X_train[inicio_rur:n, , drop = FALSE],
  use_gradient = FALSE
)

barma <- BARFIMA.fit(
  yt = y_train,
  xreg = X_train,
  p = orbarma[1],
  q = orbarma[2],
  d = FALSE,
  m = m,
  linkg = 'logit',
  xregar = TRUE,
  info = TRUE,
  report = FALSE,
  control = list(maxit = 1000)
)

karma <- KARFIMA.fit(
  yt = y_train,
  xreg = X_train,
  p = orkarma[1],
  q = orkarma[2],
  d = FALSE,
  m = m,
  rho = q,
  linkg = 'logit',
  xregar = TRUE,
  info = TRUE,
  report = FALSE,
  control = list(maxit = 1000)
)

uwarma <- UWARFIMA.fit(
  yt = y_train,
  xreg = X_train,
  p = oruwarma[1],
  q = oruwarma[2],
  d = FALSE,
  m = m,
  rho = q,
  linkg = 'logit',
  xregar = TRUE,
  info = TRUE,
  report = FALSE,
  control = list(maxit = 1000)
)

stopifnot(
  rurarma$conv == 0,
  barma$convergence == 0,
  karma$convergence == 0,
  uwarma$convergence == 0
)

print('Coeficientes RUR-ARMA')
print(rurarma$model)
print(summary(barma))
print(summary(karma))
print(summary(uwarma))

########################################
# Previsoes de um passo

g_y <- qlogis(dados$y)
eta_rur <- rep(NA_real_, nrow(dados))
erro_rur <- rep(0, nrow(dados))

coef_rur <- rurarma$coeff
alpha_rur <- unname(coef_rur['alpha'])
beta_rur <- unname(coef_rur[grep('^beta', names(coef_rur))])
phi_rur <- unname(coef_rur[grep('^phi', names(coef_rur))])
theta_rur <- unname(coef_rur[grep('^theta', names(coef_rur))])

xb_rur <- as.numeric(X %*% beta_rur)

for (t in (m + 1):nrow(dados)) {
  eta_rur[t] <- alpha_rur + xb_rur[t]
  
  if (orrur[1] > 0) {
    eta_rur[t] <- eta_rur[t] +
      sum(phi_rur * (
        g_y[t - seq_len(orrur[1])] -
          xb_rur[t - seq_len(orrur[1])]
      ))
  }
  
  if (orrur[2] > 0) {
    eta_rur[t] <- eta_rur[t] +
      sum(theta_rur * erro_rur[t - seq_len(orrur[2])])
  }
  
  erro_rur[t] <- g_y[t] - eta_rur[t]
}

ajustes_btsr <- list(
  BARMA = barma,
  KARMA = karma,
  UWARMA = uwarma
)

funcoes_extracao <- list(
  BARMA = BARFIMA.extract,
  KARMA = KARFIMA.extract,
  UWARMA = UWARFIMA.extract
)

extraidos <- list()

for (modelo in names(ajustes_btsr)) {
  coefs <- ajustes_btsr[[modelo]]$coefficients
  
  coeficientes <- list(
    alpha = unname(coefs['alpha']),
    beta = unname(coefs[grep('^beta', names(coefs))]),
    phi = unname(coefs[grep('^phi', names(coefs))]),
    theta = unname(coefs[grep('^theta', names(coefs))]),
    nu = unname(coefs['nu'])
  )
  
  argumentos <- list(
    yt = dados$y,
    xreg = X,
    coefs = coeficientes,
    m = m,
    linkg = 'logit',
    xregar = TRUE
  )
  
  if (modelo %in% c('KARMA', 'UWARMA')) {
    argumentos$rho <- q
  }
  
  extraidos[[modelo]] <- do.call(
    funcoes_extracao[[modelo]],
    argumentos
  )
  
  stopifnot(
    max(abs(
      extraidos[[modelo]]$mut[(m + 1):n] -
        ajustes_btsr[[modelo]]$fitted.values[(m + 1):n]
    )) < 1e-7
  )
}

indice <- (m + 1):nrow(dados)
y <- dados$y[indice]
datas <- dados$date[indice]

conjunto <- factor(
  ifelse(indice <= n, 'treino', 'teste'),
  levels = c('treino', 'teste')
)

mu_rur <- plogis(eta_rur[indice])

stopifnot(
  max(abs(
    mu_rur[conjunto == 'treino'] -
      tail(as.numeric(rurarma$fitted), n - m)
  )) < 1e-7
)

mu_beta <- extraidos$BARMA$mut[indice]
mu_karma <- extraidos$KARMA$mut[indice]
mu_uwarma <- extraidos$UWARMA$mut[indice]

nu_beta <- unname(barma$coefficients['nu'])
nu_karma <- unname(karma$coefficients['nu'])
nu_uwarma <- unname(uwarma$coefficients['nu'])

# MAE compara medianas; RMSE compara medias.
# Na RUR, KARMA e UWARMA, mu representa a mediana.
# Na BARMA, mu representa a media.

s_rur <- -log1p(-mu_rur)
c_rur <- -log1p(-q)

media_rur <- exp(
  log(s_rur) + .5 * log(pi) - .5 * log(c_rur) +
    s_rur^2 / (4 * c_rur) +
    pnorm(-s_rur / sqrt(2 * c_rur), log.p = TRUE)
)

b_karma <- log1p(-q) / log1p(-mu_karma^nu_karma)

media_karma <- exp(
  log(b_karma) + lbeta(1 + 1 / nu_karma, b_karma)
)

# Media Unit-Weibull: integral numerica da funcao quantil.

u <- (seq_len(2000) - .5) / 2000
media_uwarma <- numeric(length(y))

for (i in seq_along(y)) {
  media_uwarma[i] <- mean(
    exp(
      log(mu_uwarma[i]) *
        (log(u) / log(q))^(1 / nu_uwarma)
    )
  )
}

medianas <- cbind(
  RUR = mu_rur,
  BARMA = qbeta(.5, mu_beta * nu_beta, (1 - mu_beta) * nu_beta),
  KARMA = mu_karma,
  UWARMA = mu_uwarma
)

medias <- cbind(
  RUR = media_rur,
  BARMA = mu_beta,
  KARMA = media_karma,
  UWARMA = media_uwarma
)

stopifnot(
  all(is.finite(medianas)),
  all(is.finite(medias))
)

#####################################
# Residuos

residuos <- cbind(
  RUR = qnorm(
    -c_rur * (-log1p(-y) / s_rur)^2,
    lower.tail = FALSE,
    log.p = TRUE
  ),
  BARMA = qnorm(
    pbeta(
      y,
      mu_beta * nu_beta,
      (1 - mu_beta) * nu_beta,
      lower.tail = FALSE,
      log.p = TRUE
    ),
    lower.tail = FALSE,
    log.p = TRUE
  ),
  KARMA = qnorm(
    b_karma * log1p(-y^nu_karma),
    lower.tail = FALSE,
    log.p = TRUE
  ),
  UWARMA = qnorm(
    log(q) * (log(y) / log(mu_uwarma))^nu_uwarma,
    log.p = TRUE
  )
)

stopifnot(all(is.finite(residuos)))

ordens <- list(
  RUR = orrur,
  BARMA = orbarma,
  KARMA = orkarma,
  UWARMA = oruwarma
)

tabela_residuos <- list()
cont <- 1L

for (modelo in colnames(residuos)) {
  for (grupo in c('treino', 'teste')) {
    
    z <- residuos[conjunto == grupo, modelo]
    
    fitdf <- if (grupo == 'treino') {
      sum(ordens[[modelo]])
    } else {
      0L
    }
    
    tabela_residuos[[cont]] <- data.frame(
      modelo,
      conjunto = grupo,
      n = length(z),
      media = mean(z),
      desvio = sd(z),
      AD = nortest::ad.test(z)$p.value,
      Shapiro = shapiro.test(z)$p.value,
      KS_N01 = ks.test(z, 'pnorm')$p.value,
      LB10 = Box.test(
        z, lag = 10, type = 'Ljung-Box', fitdf = fitdf
      )$p.value,
      LB20 = Box.test(
        z, lag = 20, type = 'Ljung-Box', fitdf = fitdf
      )$p.value,
      BP20 = Box.test(
        z, lag = 20, type = 'Box-Pierce', fitdf = fitdf
      )$p.value,
      LB30 = Box.test(
        z, lag = 30, type = 'Ljung-Box', fitdf = fitdf
      )$p.value,
      LB_quadrados20 = Box.test(
        z^2, lag = 20, type = 'Ljung-Box'
      )$p.value
    )
    
    cont <- cont + 1L
    
    par(mfrow = c(2, 3))
    
    plot(
      datas[conjunto == grupo], z,
      type = 'l',
      xlab = 'Data',
      ylab = 'Residuo',
      main = paste(modelo, grupo)
    )
    abline(h = 0, col = 'red3', lty = 2)
    
    hist(
      z,
      probability = TRUE,
      main = 'Histograma e N(0,1)',
      xlab = 'Residuo'
    )
    curve(dnorm(x), add = TRUE, col = 'red3', lwd = 2)
    
    qqnorm(z, main = 'QQ contra N(0,1)')
    abline(0, 1, col = 'red3')
    
    acf(z, main = 'ACF dos residuos')
    pacf(z, main = 'PACF dos residuos')
    acf(z^2, main = 'ACF dos quadrados')
  }
}

par(mfrow = c(1, 1))

tabela_residuos <- do.call(rbind, tabela_residuos)

tabela_residuos$passa_todos <- rowSums(
  tabela_residuos[, c(
    'AD', 'Shapiro', 'KS_N01',
    'LB10', 'LB20', 'BP20', 'LB30', 'LB_quadrados20'
  )] > .05
) == 8

print(tabela_residuos, row.names = FALSE, digits = 4)

#######################################
# Criterios de ajuste e previsao

ajustes <- c(list(RUR = rurarma), ajustes_btsr)
table_aic <- list()

for (modelo in names(ajustes)) {
  ajuste <- ajustes[[modelo]]
  
  loglik <- if (modelo == 'RUR') {
    ajuste$loglik
  } else {
    ajuste$sll
  }
  
  k <- if (modelo == 'RUR') {
    length(ajuste$coeff)
  } else {
    length(ajuste$coefficients)
  }
  
  table_aic[[modelo]] <- data.frame(
    modelo,
    p = ordens[[modelo]][1],
    q = ordens[[modelo]][2],
    logLik = loglik,
    parametros = k,
    AIC = -2 * loglik + 2 * k,
    BIC = -2 * loglik + log(n - m) * k
  )
}

table_aic <- do.call(rbind, table_aic)
table_aic <- table_aic[order(table_aic$AIC), ]

print(table_aic, row.names = FALSE)

resultados <- list()
cont <- 1L

for (modelo in colnames(medianas)) {
  for (grupo in c('treino', 'teste')) {
    pos <- conjunto == grupo
    
    resultados[[cont]] <- data.frame(
      modelo,
      conjunto = grupo,
      n = sum(pos),
      MAE = mean(abs(y[pos] - medianas[pos, modelo])),
      RMSE = sqrt(mean((y[pos] - medias[pos, modelo])^2))
    )
    
    cont <- cont + 1L
  }
}

resultados <- do.call(rbind, resultados)

print(resultados, row.names = FALSE, digits = 6)

results_outsample <- subset(resultados, conjunto == 'teste')
results_outsample <- results_outsample[order(results_outsample$MAE), ]

print(results_outsample, row.names = FALSE, digits = 6)

#########################
# Plots comparativos

print(
  ggplot(table_aic, aes(reorder(modelo, AIC), AIC)) +
    geom_col(fill = 'steelblue') +
    coord_flip() +
    labs(
      x = 'Modelo',
      y = 'AIC',
      title = 'Ajuste no treino'
    ) +
    theme_bw()
)

dados_previsoes <- list()

for (modelo in colnames(medianas)) {
  dados_previsoes[[modelo]] <- data.frame(
    date = datas,
    observado = y,
    mediana = medianas[, modelo],
    conjunto,
    modelo
  )
}

dados_previsoes <- do.call(rbind, dados_previsoes)

print(
  ggplot(subset(dados_previsoes, modelo == 'RUR'), aes(date)) +
    geom_line(
      aes(y = observado, color = 'Observado'),
      linewidth = .45
    ) +
    geom_line(
      aes(y = mediana, color = 'RUR'),
      linewidth = .5
    ) +
    facet_wrap(~conjunto, ncol = 1, scales = 'free_x') +
    scale_color_manual(
      values = c(Observado = 'grey25', RUR = 'steelblue')
    ) +
    labs(
      x = 'Data',
      y = 'Fracao de nuvens',
      color = '',
      title = 'RUR: treino e previsoes de um passo no teste'
    ) +
    theme_bw()
)

print(
  ggplot(subset(dados_previsoes, conjunto == 'teste'), aes(date)) +
    geom_line(
      aes(y = observado),
      color = 'grey25',
      linewidth = .4
    ) +
    geom_line(
      aes(y = mediana),
      color = 'steelblue',
      linewidth = .5
    ) +
    facet_wrap(~modelo, ncol = 2) +
    labs(
      x = 'Data',
      y = 'Fracao de nuvens',
      title = 'Medianas previstas em 2025',
      subtitle = 'Cinza: observado; azul: previsao de um passo'
    ) +
    theme_bw()
)
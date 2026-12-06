# R/funcoes.R
# Funções auxiliares do pipeline, sem dependência de dados locais.
#   A. Tendência: Mann-Kendall e Sen, FDR, TFPW, significância e poder
#   B. Correlações: bootstrap por blocos, permutação, jackknife
#   C. Métricas de predição e validação cruzada
#   D. Geometria e variografia

# ---- A. Tendência ----

#' Mann-Kendall + inclinação de Sen para cada linha de uma matriz (pixel x ano).
#' Aceita NA. Não aplica correção de empates na variância de S; devolve o IC
#' de Sen (Gilbert, 1987). Variância n(n-1)(2n+5)/18.
mk_sen_matriz <- function(mat, anos = seq_len(ncol(mat)), conf = 0.95) {
  mat <- as.matrix(mat)
  n_col <- ncol(mat)
  pares <- utils::combn(n_col, 2)
  dT <- anos[pares[2, ]] - anos[pares[1, ]]
  dY <- mat[, pares[2, ], drop = FALSE] - mat[, pares[1, ], drop = FALSE]

  S <- rowSums(sign(dY), na.rm = TRUE)
  n_val <- rowSums(!is.na(mat))

  termo_empates <- apply(mat, 1, function(x) {
    x <- x[!is.na(x)]
    if (length(x) < 2) return(0)
    tt <- tabulate(match(x, unique(x)))
    tt <- tt[tt > 1]
    sum(tt * (tt - 1) * (2 * tt + 5))
  })
  # Sem correção de empates, como descrito em Material and Methods (eq. 7).
  # termo_empates é mantido apenas para informar tem_empates.
  var_S <- n_val * (n_val - 1) * (2 * n_val + 5) / 18

  Z <- ifelse(S > 0, (S - 1) / sqrt(var_S), ifelse(S < 0, (S + 1) / sqrt(var_S), 0))
  p <- 2 * (1 - stats::pnorm(abs(Z)))
  p[n_val < 4] <- NA_real_

  incl <- sweep(dY, 2, dT, "/")
  sen <- apply(incl, 1, stats::median, na.rm = TRUE)

  z_alfa <- stats::qnorm(1 - (1 - conf) / 2)
  ic <- t(vapply(seq_len(nrow(incl)), function(i) {
    d <- sort(incl[i, ][!is.na(incl[i, ])])
    N <- length(d)
    if (N < 3 || is.na(var_S[i])) return(c(NA_real_, NA_real_))
    C <- z_alfa * sqrt(var_S[i])
    M1 <- (N - C) / 2
    M2 <- (N + C) / 2
    c(d[max(1, floor(M1))], d[min(N, ceiling(M2 + 1))])
  }, numeric(2)))

  data.frame(sen_slope = sen, sen_lo = ic[, 1], sen_hi = ic[, 2],
             mk_S = S, mk_var_S = var_S, mk_Z = Z, mk_p = p,
             n_validos = n_val, tem_empates = termo_empates > 0)
}

#' Versão rápida (sem NA, sem correção de empates) só do valor-p do MK, para
#' permutações e simulações de poder.
mk_p_rapido <- function(mat) {
  n_col <- ncol(mat)
  pares <- utils::combn(n_col, 2)
  S <- rowSums(sign(mat[, pares[2, ], drop = FALSE] - mat[, pares[1, ], drop = FALSE]))
  var_S <- n_col * (n_col - 1) * (2 * n_col + 5) / 18
  Z <- ifelse(S > 0, (S - 1) / sqrt(var_S), ifelse(S < 0, (S + 1) / sqrt(var_S), 0))
  2 * (1 - stats::pnorm(abs(Z)))
}

#' Benjamini-Hochberg (controle da taxa de falsas descobertas).
#' Devolve o valor-q e o indicador de rejeição; NA não entra em m.
fdr_bh <- function(p, q = 0.05) {
  qv <- stats::p.adjust(p, method = "BH")
  list(q = qv, rejeita = qv <= q, n_rejeitados = sum(qv <= q, na.rm = TRUE),
       m = sum(!is.na(p)))
}

#' Significância de campo de Wilks (2016): aplica o BH com alfa_FDR = 2 x
#' alfa_global. Se nenhum p-valor for rejeitado, o campo não é significativo.
significancia_campo_wilks <- function(p, alfa_global = 0.05) {
  res <- fdr_bh(p, q = 2 * alfa_global)
  list(campo_significativo = res$n_rejeitados > 0,
       n_rejeitados = res$n_rejeitados, frac_rejeitada = res$n_rejeitados / res$m)
}

#' Autocorrelação de lag 1 dos resíduos após remover a tendência de Sen.
r1_residuos_sen <- function(mat, anos = seq_len(ncol(mat)), sen = NULL) {
  if (is.null(sen)) sen <- mk_sen_matriz(mat, anos)$sen_slope
  vapply(seq_len(nrow(mat)), function(i) {
    x <- mat[i, ] - sen[i] * anos
    x <- x - stats::median(x, na.rm = TRUE)
    if (sum(!is.na(x)) < 5) return(NA_real_)
    stats::cor(x[-1], x[-length(x)], use = "complete.obs")
  }, numeric(1))
}

#' Mann-Kendall com pré-branqueamento livre de tendência (TFPW; Yue et al.,
#' 2002). O pré-branqueamento só é aplicado nos pixels em que o r1 dos
#' resíduos excede o limiar (por padrão 1,96/sqrt(n)); nos demais o resultado
#' é o do teste usual.
mk_tfpw <- function(mat, anos = seq_len(ncol(mat)), limiar_r1 = NULL) {
  n_col <- ncol(mat)
  if (is.null(limiar_r1)) limiar_r1 <- 1.96 / sqrt(n_col)
  base <- mk_sen_matriz(mat, anos)
  r1 <- r1_residuos_sen(mat, anos, base$sen_slope)
  usar <- !is.na(r1) & abs(r1) > limiar_r1
  mat2 <- mat
  if (any(usar)) {
    for (i in which(usar)) {
      x_sem <- mat[i, ] - base$sen_slope[i] * anos
      y <- c(NA_real_, x_sem[-1] - r1[i] * x_sem[-n_col])
      mat2[i, ] <- y + base$sen_slope[i] * anos
    }
  }
  res <- mk_sen_matriz(mat2, anos)
  data.frame(sen_slope_tfpw = res$sen_slope, mk_p_tfpw = res$mk_p,
             r1 = r1, prebranqueado = usar)
}

#' Teste de campo por permutação (Livezey & Chen, 1983): embaralha a ordem dos
#' anos igualmente em todos os pixels (preserva a dependência espacial) e
#' compara a fração observada de pixels significativos com a distribuição nula.
perm_campo_mk <- function(mat, alfa = 0.05, B = 999, seed = 42) {
  set.seed(seed)
  obs <- mean(mk_p_rapido(mat) < alfa, na.rm = TRUE)
  nulo <- vapply(seq_len(B), function(b) {
    mean(mk_p_rapido(mat[, sample(ncol(mat))]) < alfa, na.rm = TRUE)
  }, numeric(1))
  list(frac_observada = obs, frac_nula = nulo,
       p_campo = (1 + sum(nulo >= obs)) / (B + 1),
       nulo_q95 = unname(stats::quantile(nulo, 0.95)))
}

#' Poder do MK por simulação. Série: b * t + e, com e ~ AR(1) de variância
#' marginal sigma^2. Devolve o poder para cada inclinação testada.
poder_mk_sim <- function(sigma, inclinacoes, n = 16, phi = 0, B = 4000,
                         alfa = 0.05, seed = 42) {
  set.seed(seed)
  t_ <- seq_len(n)
  vapply(inclinacoes, function(b) {
    e <- matrix(0, B, n)
    e[, 1] <- stats::rnorm(B, 0, sigma)
    inov <- sigma * sqrt(1 - phi^2)
    for (j in 2:n) e[, j] <- phi * e[, j - 1] + stats::rnorm(B, 0, inov)
    y <- sweep(e, 2, b * t_, "+")
    mean(mk_p_rapido(y) < alfa)
  }, numeric(1))
}

#' Menor inclinação detectável com poder alvo, por interpolação linear da
#' curva de poder.
inclinacao_minima_detectavel <- function(inclinacoes, poder, alvo = 0.8) {
  if (max(poder) < alvo) return(NA_real_)
  stats::approx(poder, inclinacoes, xout = alvo, ties = "ordered")$y
}

# ---- B. Correlações ----

spearman_parcial <- function(x, y, z) {
  rx <- rank(x); ry <- rank(y); rz <- rank(z)
  stats::cor(stats::residuals(stats::lm(rx ~ rz)), stats::residuals(stats::lm(ry ~ rz)))
}

#' Bootstrap por blocos espaciais (reamostra blocos inteiros com reposição),
#' que respeita a autocorrelação espacial entre pixels vizinhos.
boot_blocos_correlacao <- function(x, y, bloco, z = NULL, B = 1000, seed = 42) {
  set.seed(seed)
  idx <- split(seq_along(x), bloco)
  nb <- length(idx)
  est <- function(i) {
    if (is.null(z)) stats::cor(x[i], y[i], method = "spearman") else spearman_parcial(x[i], y[i], z[i])
  }
  reps <- vapply(seq_len(B), function(b) est(unlist(idx[sample(nb, nb, replace = TRUE)], use.names = FALSE)),
                 numeric(1))
  list(estimativa = est(seq_along(x)), ic95 = unname(stats::quantile(reps, c(0.025, 0.975))),
       n_blocos = nb, reps = reps)
}

#' Valor-p de permutação bilateral para o Spearman (amostras pequenas).
perm_spearman <- function(x, y, B = 20000, seed = 42) {
  set.seed(seed)
  rx <- rank(x); ry <- rank(y)
  obs <- stats::cor(rx, ry)
  nulo <- vapply(seq_len(B), function(b) stats::cor(rx, sample(ry)), numeric(1))
  (1 + sum(abs(nulo) >= abs(obs) - 1e-12)) / (B + 1)
}

#' Estatísticas de robustez para as correlações por mesorregião (n pequeno):
#' Spearman, valor-p de permutação, IC bootstrap (reamostrando mesorregiões),
#' amplitude do jackknife (deixa uma mesorregião de fora) e p ajustado (BH)
#' entre as classes de uso testadas.
estatisticas_correlacao_meso <- function(cor_df, B_boot = 5000, B_perm = 20000, seed = 42) {
  classes <- unique(cor_df$classe)
  out <- lapply(classes, function(cl) {
    d <- cor_df[cor_df$classe == cl & !is.na(cor_df$delta_uso) & !is.na(cor_df$delta_tmax_medio), ]
    n <- nrow(d)
    if (n < 5 || stats::sd(d$delta_uso) == 0) {
      return(data.frame(classe = cl, n = n, rho = NA_real_, p_perm = NA_real_,
                        ic_lo = NA_real_, ic_hi = NA_real_, loo_min = NA_real_, loo_max = NA_real_))
    }
    rho <- stats::cor(d$delta_uso, d$delta_tmax_medio, method = "spearman")
    set.seed(seed)
    bt <- vapply(seq_len(B_boot), function(b) {
      i <- sample(n, n, replace = TRUE)
      if (stats::sd(d$delta_uso[i]) == 0 || stats::sd(d$delta_tmax_medio[i]) == 0) return(NA_real_)
      stats::cor(d$delta_uso[i], d$delta_tmax_medio[i], method = "spearman")
    }, numeric(1))
    loo <- vapply(seq_len(n), function(i)
      stats::cor(d$delta_uso[-i], d$delta_tmax_medio[-i], method = "spearman"), numeric(1))
    data.frame(classe = cl, n = n, rho = rho,
               p_perm = perm_spearman(d$delta_uso, d$delta_tmax_medio, B = B_perm, seed = seed),
               ic_lo = unname(stats::quantile(bt, 0.025, na.rm = TRUE)),
               ic_hi = unname(stats::quantile(bt, 0.975, na.rm = TRUE)),
               loo_min = min(loo), loo_max = max(loo))
  })
  res <- do.call(rbind, out)
  res$p_bh <- stats::p.adjust(res$p_perm, method = "BH")
  res[order(-abs(res$rho)), ]
}

# ---- C. Métricas de predição e validação cruzada ----

ccc_lin <- function(obs, pred) {
  ok <- stats::complete.cases(obs, pred); obs <- obs[ok]; pred <- pred[ok]; n <- length(obs)
  vo <- stats::var(obs) * (n - 1) / n; vp <- stats::var(pred) * (n - 1) / n
  cv <- stats::cov(obs, pred) * (n - 1) / n
  2 * cv / (vo + vp + (mean(obs) - mean(pred))^2)
}
nse_calc <- function(obs, pred) {
  ok <- stats::complete.cases(obs, pred); obs <- obs[ok]; pred <- pred[ok]
  1 - sum((obs - pred)^2) / sum((obs - mean(obs))^2)
}
willmott_d2 <- function(obs, pred) {
  ok <- stats::complete.cases(obs, pred); obs <- obs[ok]; pred <- pred[ok]
  mo <- mean(obs)
  1 - sum((obs - pred)^2) / sum((abs(pred - mo) + abs(obs - mo))^2)
}
crps_gauss <- function(y, mu, sigma) {
  z <- (y - mu) / sigma
  sigma * (z * (2 * stats::pnorm(z) - 1) + 2 * stats::dnorm(z) - 1 / sqrt(pi))
}
picp_nivel <- function(obs, pred, sd, nivel = 0.95) {
  q <- stats::qnorm(1 - (1 - nivel) / 2)
  mean(abs(obs - pred) <= q * sd, na.rm = TRUE)
}

#' Todas as métricas de uma vez. Se `variancia` for informada, calcula MSDR e
#' devolve CRPS/PICP tanto com a variância bruta quanto corrigida pelo MSDR
#' (o artigo reporta a versão corrigida para os dois métodos).
metricas_predicao <- function(obs, pred, variancia = NULL) {
  ok <- stats::complete.cases(obs, pred)
  obs <- obs[ok]; pred <- pred[ok]
  if (!is.null(variancia)) variancia <- variancia[ok]
  res <- data.frame(N = length(obs), ME = mean(obs - pred),
                    RMSE = sqrt(mean((obs - pred)^2)), MAE = mean(abs(obs - pred)),
                    R2 = stats::cor(obs, pred)^2, NSE = nse_calc(obs, pred),
                    CCC = ccc_lin(obs, pred), Willmott_d = willmott_d2(obs, pred))
  if (!is.null(variancia)) {
    msdr <- mean((obs - pred)^2 / variancia)
    sd_b <- sqrt(variancia); sd_c <- sqrt(variancia * msdr)
    res$MSDR <- msdr
    res$CRPS_bruto <- mean(crps_gauss(obs, pred, sd_b))
    res$CRPS_corrigido <- mean(crps_gauss(obs, pred, sd_c))
    res$PICP95_bruto <- picp_nivel(obs, pred, sd_b)
    res$PICP95_corrigido <- picp_nivel(obs, pred, sd_c)
  }
  res
}

#' Blocos espaciais (grade) sorteados em k folds. Mesma regra da CV de 03b_predicao_e_validacao.R.
criar_folds_blocos <- function(Xc, Yc, tamanho_bloco, n_folds = 10, seed = 42) {
  bloco_id <- paste(floor(Xc / tamanho_bloco), floor(Yc / tamanho_bloco), sep = "_")
  unicos <- unique(bloco_id)
  set.seed(seed)
  mapa <- stats::setNames(sample(rep(seq_len(n_folds), length.out = length(unicos))), unicos)
  list(fold = unname(mapa[bloco_id]), bloco_id = bloco_id)
}

ajustar_variograma_residuo <- function(dados_sf, modelos = MODELOS_VARIOGRAMA,
                                       cutoff = 350000, width = 20000) {
  vgm_emp <- gstat::variogram(residuo ~ 1, data = dados_sf, cutoff = cutoff, width = width)
  sill0 <- max(vgm_emp$gamma); nugget0 <- min(vgm_emp$gamma); psill0 <- sill0 - nugget0
  res <- purrr::map(modelos, function(m) {
    tryCatch({
      ini <- if (!is.null(m$kappa)) gstat::vgm(psill = psill0, model = m$model, range = 150000, nugget = nugget0, kappa = m$kappa)
             else gstat::vgm(psill = psill0, model = m$model, range = 150000, nugget = nugget0)
      fit <- suppressWarnings(gstat::fit.variogram(vgm_emp, ini, fit.method = 7))
      sqm <- attr(fit, "SSErr"); if (is.null(sqm)) sqm <- NA_real_
      list(nome = m$nome, SQM = sqm, fit_obj = fit)
    }, error = function(e) NULL)
  })
  res <- purrr::compact(res)
  res <- res[!vapply(res, function(r) is.na(r$SQM), logical(1))]
  if (length(res) == 0) return(NULL)
  best <- res[[which.min(vapply(res, function(r) r$SQM, numeric(1)))]]
  list(fit = best$fit_obj, nome = best$nome, vgm_emp = vgm_emp)
}

alcance_pratico_vgm <- function(fit_vgm) {
  modelo <- as.character(fit_vgm$model[2]); a <- fit_vgm$range[2]
  a * switch(modelo, "Sph" = 1, "Exp" = 3, "Gau" = sqrt(3), "Mat" = 3, 3)
}

#' Regression-kriging com validação cruzada por folds pré-definidos.
#' Tendência (OLS) e variograma do resíduo são reajustados só com o treino.
#' Se `formula_completa` for informada, a fórmula da tendência também é
#' reselecionada por stepAIC dentro de cada fold de treino (sem vazamento).
rk_cv_folds <- function(dados_sf, formula_trend, folds, formula_completa = NULL,
                        modelos = MODELOS_VARIOGRAMA, nmax = 40, nmin = 5) {
  dados_sf$.rowid <- seq_len(nrow(dados_sf))
  purrr::map_dfr(sort(unique(folds)), function(i) {
    treino <- dados_sf[folds != i, ]
    teste  <- dados_sf[folds == i, ]
    fml <- formula_trend
    if (!is.null(formula_completa)) {
      treino_df <- sf::st_drop_geometry(treino)
      # a data.frame é embutida na chamada para que o stepAIC a encontre
      # (ele reavalia a chamada de lm() fora desta função)
      m0 <- eval(bquote(stats::lm(.(formula_completa), data = .(treino_df))))
      fml <- stats::formula(MASS::stepAIC(m0, direction = "both", trace = FALSE))
    }
    mod <- stats::lm(fml, data = sf::st_drop_geometry(treino))
    treino$residuo <- stats::residuals(mod)
    pred_trend <- as.numeric(stats::predict(mod, newdata = sf::st_drop_geometry(teste)))
    vg <- ajustar_variograma_residuo(treino, modelos)
    if (is.null(vg)) { message("   fold ", i, ": nenhum variograma convergiu, fold sem predição"); return(NULL) }
    kr <- tryCatch(
      gstat::krige(residuo ~ 1, locations = treino, newdata = teste, model = vg$fit,
                   nmax = nmax, nmin = nmin, maxdist = alcance_pratico_vgm(vg$fit), debug.level = 0),
      error = function(e) NULL)
    if (is.null(kr)) { message("   fold ", i, ": krigagem falhou, fold sem predição"); return(NULL) }
    pred <- pred_trend + kr$var1.pred
    data.frame(id = teste$.rowid, fold = i, observed = sf::st_drop_geometry(teste)[[as.character(fml[[2]])]],
               var1.pred = pred, var1.var = kr$var1.var,
               residual = sf::st_drop_geometry(teste)[[as.character(fml[[2]])]] - pred,
               modelo_vgm = vg$nome,
               termos = paste(attr(stats::terms(fml), "term.labels"), collapse = " + "))
  })
}

#' Bootstrap por blocos espaciais para a diferença pareada entre dois métodos
#' (RMSE e NSE), calculada com somas por bloco para ser rápida.
boot_pareado_blocos <- function(obs, pred_a, pred_b, bloco, B = 2000, seed = 42) {
  set.seed(seed)
  b <- factor(bloco)
  agg <- function(v) as.numeric(tapply(v, b, sum))
  n_b <- agg(rep(1, length(obs)))
  se_a <- agg((obs - pred_a)^2); se_b <- agg((obs - pred_b)^2)
  so <- agg(obs); so2 <- agg(obs^2)
  stat <- function(w) {
    N <- sum(w * n_b)
    sst <- sum(w * so2) - sum(w * so)^2 / N
    c(rmse_a = sqrt(sum(w * se_a) / N), rmse_b = sqrt(sum(w * se_b) / N),
      nse_a = 1 - sum(w * se_a) / sst, nse_b = 1 - sum(w * se_b) / sst)
  }
  obs_stat <- stat(rep(1, nlevels(b)))
  reps <- t(vapply(seq_len(B), function(k) {
    stat(tabulate(sample(nlevels(b), nlevels(b), replace = TRUE), nlevels(b)))
  }, numeric(4)))
  d_rmse <- reps[, "rmse_a"] - reps[, "rmse_b"]
  d_nse  <- reps[, "nse_a"]  - reps[, "nse_b"]
  data.frame(
    metrica = c("RMSE_a", "RMSE_b", "NSE_a", "NSE_b", "dif_RMSE (a - b)", "dif_NSE (a - b)"),
    estimativa = c(obs_stat, obs_stat["rmse_a"] - obs_stat["rmse_b"], obs_stat["nse_a"] - obs_stat["nse_b"]),
    ic_lo = c(sapply(1:4, function(j) stats::quantile(reps[, j], 0.025)),
              stats::quantile(d_rmse, 0.025), stats::quantile(d_nse, 0.025)),
    ic_hi = c(sapply(1:4, function(j) stats::quantile(reps[, j], 0.975)),
              stats::quantile(d_rmse, 0.975), stats::quantile(d_nse, 0.975)),
    row.names = NULL)
}

# ---- D. Geometria e variografia ----

#' Contorno de MG (geobr; se indisponível, shapefile local).
obter_mg_uf <- function(crs = 4326) {
  res <- tryCatch(geobr::read_state(code_state = "MG", year = 2020, showProgress = FALSE),
                  error = function(e) NULL)
  if (is.null(res) && file.exists(SHP_MG)) res <- sf::st_read(SHP_MG, quiet = TRUE)
  if (!is.null(res)) res <- sf::st_transform(res, crs)
  res
}

#' Converte lon/lat em pontos EPSG:5880 com coordenadas X e Y em metros.
#' Com `centro`, acrescenta as coordenadas centralizadas Xc e Yc.
projetar_pontos <- function(dados, centro = NULL) {
  pts <- sf::st_as_sf(dados, coords = c("lon", "lat"), crs = 4326)
  pts <- sf::st_transform(pts, 5880)
  xy <- sf::st_coordinates(pts)
  pts$X <- xy[, 1]
  pts$Y <- xy[, 2]
  if (!is.null(centro)) {
    pts$Xc <- pts$X - centro[["X_centro"]]
    pts$Yc <- pts$Y - centro[["Y_centro"]]
  }
  pts
}

#' Proporção de observações dentro do intervalo [lower, upper].
picp_intervalo <- function(obs, lower, upper) mean(obs >= lower & obs <= upper, na.rm = TRUE)

# 03b_predicao_e_validacao.R
# Predição da Tmax média e validação cruzada espacial: KED local (CV aleatória
# e em blocos de 100 km, mapa final), métricas adicionais e regression-kriging
# nos mesmos folds, com a tabela comparativa dos dois métodos.
#
# Requer : 03a_estrutura_espacial.R (fórmula, variograma e centro das coordenadas)
# Saídas : resultados/01_tmax_media_decada, 07_metricas_adicionais, 08_regression_kriging

if (!exists("DIR_CODIGO")) DIR_CODIGO <- getwd()
source(file.path(DIR_CODIGO, "00_config.R"))

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(gstat)
  library(parallel)
  library(viridis)
})

out_dir <- criar_saida(DIR_KED)

dados_decada <- readRDS(ARQ_BASE_PERIODO)
centro       <- readRDS(file.path(out_dir, "centro_coordenadas.rds"))
X_centro     <- centro[["X_centro"]]
Y_centro     <- centro[["Y_centro"]]
dados_sf     <- projetar_pontos(dados_decada, centro)
FORMULA_KED  <- readRDS(file.path(out_dir, "formula_ked_selecionada.rds"))
fit_melhor   <- readRDS(file.path(out_dir, "modelo_selecionado.rds"))
MAXDIST      <- alcance_pratico_vgm(fit_melhor)   # além do alcance prático não há dependência espacial

# ---- 1. Validação cruzada do KED: aleatória x blocos espaciais ----
cat("1. Validação cruzada do KED (aleatória x blocos espaciais)...\n")

range_ajustado <- fit_melhor$range[2]
block_size <- tamanho_bloco_espacial(fit_melhor)
cat("   Alcance ajustado:", round(range_ajustado/1000,1), "km | Tamanho do bloco espacial:",
    round(block_size/1000,1), "km | regra:", REGRA_BLOCO, "\n")

n_folds <- N_FOLDS
set.seed(SEED_GLOBAL)

# A ordem dos sorteios (aleatório e depois blocos) define os folds do artigo
dados_sf$fold_aleatorio <- sample(rep(1:n_folds, length.out = nrow(dados_sf)))

dados_sf <- dados_sf %>%
  mutate(
    bloco_x  = floor(Xc / block_size),
    bloco_y  = floor(Yc / block_size),
    bloco_id = paste(bloco_x, bloco_y, sep = "_")
  )
blocos_unicos <- unique(dados_sf$bloco_id)
bloco_fold <- setNames(sample(rep(1:n_folds, length.out = length(blocos_unicos))), blocos_unicos)
dados_sf$fold_espacial <- bloco_fold[dados_sf$bloco_id]

saveRDS(data.frame(X = dados_sf$X, Y = dados_sf$Y, bloco_id = dados_sf$bloco_id,
                   fold_aleatorio = dados_sf$fold_aleatorio, fold_espacial = dados_sf$fold_espacial,
                   block_size = block_size),
        file.path(out_dir, "folds_cv.rds"))
cat("   N blocos espaciais únicos:", length(blocos_unicos), "\n")

n_cores <- min(2, max(1, detectCores() - 1))
cl <- makeCluster(n_cores)
clusterExport(cl, c("dados_sf", "FORMULA_KED", "fit_melhor", "NMAX", "OMAX", "NMIN", "MAXDIST"))
clusterEvalQ(cl, { library(gstat); library(sf) })

resultado_cv <- parLapply(cl, list(aleatorio = "fold_aleatorio", espacial = "fold_espacial"), function(fv) {
  krige.cv(formula = FORMULA_KED, locations = dados_sf, model = fit_melhor,
           nmax = NMAX, omax = OMAX, nmin = NMIN, maxdist = MAXDIST, nfold = dados_sf[[fv]])
})
stopCluster(cl)

xval_aleatorio <- resultado_cv$aleatorio
xval_espacial  <- resultado_cv$espacial

saveRDS(xval_aleatorio, file.path(out_dir, "xval_resultado_ked_ALEATORIO.rds"))
saveRDS(xval_espacial,  file.path(out_dir, "xval_resultado_ked_ESPACIAL.rds"))

write_csv(st_drop_geometry(xval_aleatorio), file.path(out_dir, "xval_02_dados_ALEATORIO.csv"))
write_csv(st_drop_geometry(xval_espacial),  file.path(out_dir, "xval_03b_dados_ESPACIAL_BRUTO_NAO_FILTRADO.csv"))

# Contagem de pontos sem predição (NA) e com resíduo implausível
diagnostico_sanidade <- function(xval, nome) {
  n_total <- nrow(xval)
  n_na    <- sum(is.na(xval$residual))
  n_implausivel <- sum(abs(xval$residual) > FILTRO_RESIDUO_IMPLAUSIVEL_C, na.rm = TRUE)
  data.frame(CV = nome, N_total = n_total, N_sem_predicao_NA = n_na,
             Pct_NA = round(100 * n_na / n_total, 2),
             N_residuo_implausivel_gt20C = n_implausivel,
             Pct_implausivel = round(100 * n_implausivel / n_total, 2))
}
sanidade <- bind_rows(diagnostico_sanidade(xval_aleatorio, "Aleatória"),
                       diagnostico_sanidade(xval_espacial, "Blocos espaciais"))
write_csv(sanidade, file.path(out_dir, "xval_00_diagnostico_sanidade.csv"))
cat("   Diagnóstico de sanidade da CV (NA = sem vizinhos suficientes; implausível = |residuo|>20°C):\n")
print(sanidade)

n_implausivel_espacial <- sum(abs(xval_espacial$residual) > FILTRO_RESIDUO_IMPLAUSIVEL_C, na.rm = TRUE)
pct_implausivel_espacial <- round(100 * n_implausivel_espacial / nrow(xval_espacial), 2)
cat(sprintf("   Filtrando %d pontos (%.2f%%) com resíduo implausível (>%d°C) da referência oficial...\n",
            n_implausivel_espacial, pct_implausivel_espacial, FILTRO_RESIDUO_IMPLAUSIVEL_C))

# Referência oficial: resíduos implausíveis removidos; a versão bruta fica salva para auditoria
saveRDS(xval_espacial, file.path(out_dir, "xval_resultado_ked_ESPACIAL_BRUTO_NAO_FILTRADO.rds"))
xval_espacial_oficial <- xval_espacial %>%
  filter(is.na(residual) | abs(residual) <= FILTRO_RESIDUO_IMPLAUSIVEL_C)

# Métricas de erro da CV, ignorando pontos sem predição
calc_metricas <- function(xval, nome) {
  xval <- xval %>% filter(!is.na(residual))
  ME   <- mean(xval$residual, na.rm=TRUE)
  RMSE <- sqrt(mean(xval$residual^2, na.rm=TRUE))
  MAE  <- mean(abs(xval$residual), na.rm=TRUE)
  MSDR <- mean(xval$residual^2 / xval$var1.var, na.rm=TRUE)
  R2   <- cor(xval$observed, xval$var1.pred, use="complete.obs")^2
  MedAE <- median(abs(xval$residual), na.rm=TRUE)
  data.frame(CV = nome, N_usado = nrow(xval), ME = round(ME,4), RMSE = round(RMSE,4), MAE = round(MAE,4),
             MedAE = round(MedAE,4), MSDR = round(MSDR,4), R2 = round(R2,4))
}

metricas_comparacao <- bind_rows(
  calc_metricas(xval_aleatorio, "Aleatória (metodo original, k=10)"),
  calc_metricas(xval_espacial,  "Blocos espaciais, BRUTA sem filtro (k=10)"),
  calc_metricas(xval_espacial_oficial, "Blocos espaciais, filtrada (oficial, k=10)")
)
write_csv(metricas_comparacao, file.path(out_dir, "xval_01_metricas_COMPARACAO.csv"))
cat("   Aleatória x blocos espaciais (bruta e filtrada):\n")
print(metricas_comparacao)

xval <- xval_espacial_oficial
saveRDS(xval, file.path(out_dir, "xval_resultado_ked_ESPACIAL.rds"))
write_csv(st_drop_geometry(xval), file.path(out_dir, "xval_03_dados_ESPACIAL.csv"))
metricas <- calc_metricas(xval, "Blocos espaciais (oficial, filtrada)") %>% select(-CV)
write_csv(metricas, file.path(out_dir, "xval_01_metricas.csv"))

# ---- 2. Mapa final do KED ----
cat("2. Krigagem com deriva externa na grade de 0,05°...\n")
mg_geo <- obter_mg_uf(4326)
grid_wgs <- st_make_grid(mg_geo, cellsize = 0.05, what = "centers") %>% st_as_sf() %>% st_filter(mg_geo)

referencia_sf <- dados_decada %>% st_as_sf(coords = c("lon", "lat"), crs = 4326)
idx_vizinho <- st_nearest_feature(grid_wgs, referencia_sf)

grid_pred <- grid_wgs %>%
  st_transform(5880) %>%
  mutate(
    X = st_coordinates(.)[,1], Y = st_coordinates(.)[,2],
    Xc = X - X_centro, Yc = Y - Y_centro,
    altitude = referencia_sf$altitude[idx_vizinho],
    ndvi_media_decada = referencia_sf$ndvi_media_decada[idx_vizinho]
  )

krig_result <- krige(FORMULA_KED, locations = dados_sf, newdata = grid_pred, model = fit_melhor,
                      nmax = NMAX, omax = OMAX, nmin = NMIN, maxdist = MAXDIST)

grid_plot <- krig_result %>%
  st_transform(4326) %>%
  mutate(lon = st_coordinates(.)[,1], lat = st_coordinates(.)[,2], tmax_pred = var1.pred, tmax_var = var1.var,
         altitude = grid_pred$altitude, ndvi_media_decada = grid_pred$ndvi_media_decada) %>%
  st_drop_geometry()

n_na_mapa <- sum(is.na(grid_plot$tmax_pred))
if (n_na_mapa > 0) {
  cat("   ATENÇÃO:", n_na_mapa, "pixels do mapa final ficaram sem predição (nmin não atingido).\n")
}

n_implausivel_mapa <- sum(abs(grid_plot$tmax_pred) > 60 | grid_plot$tmax_pred < 0, na.rm = TRUE)
if (n_implausivel_mapa > 0) {
  cat("   ATENÇÃO:", n_implausivel_mapa, "pixels do mapa final com predição implausível — definindo como NA.\n")
  grid_plot$tmax_pred[abs(grid_plot$tmax_pred) > 60 | grid_plot$tmax_pred < 0] <- NA
}

saveRDS(krig_result, file.path(out_dir, "krig_resultado.rds"))
write_csv(grid_plot,  file.path(out_dir, "krig_grid_resultado.csv"))

p_pred <- ggplot() +
  geom_tile(data = grid_plot, aes(x = lon, y = lat, fill = tmax_pred)) +
  scale_fill_viridis_c(option = "inferno", name = "Mean Tmax (°C)") +
  geom_sf(data = mg_geo, fill = NA, color = "black", linewidth = 0.5) +
  labs(title = "Kriging with External Drift (KED) — Predicted Mean Tmax (MG)", x = "Longitude", y = "Latitude") +
  theme_minimal()

ggsave(file.path(out_dir, "krig_01_mapa_predicao.png"), p_pred, width = 10, height = 8, dpi = 600)

# ---- 3. Métricas adicionais do KED (CCC, Willmott, NSE, CRPS, PICP) ----
cat("3. Métricas adicionais do KED...\n")
out_dir <- criar_saida("07_metricas_adicionais")
xval_ked <- readRDS(caminho_resultado(DIR_KED, "xval_resultado_ked_ESPACIAL.rds")) %>% st_drop_geometry()
metricas_cv_ked <- read_csv(caminho_resultado(DIR_KED, "xval_01_metricas.csv"), show_col_types = FALSE)
MSDR <- metricas_cv_ked$MSDR[1]
cat("   MSDR (correção da variância de krigagem):", MSDR, "\n")

obs_ked  <- xval_ked$observed
pred_ked <- xval_ked$var1.pred
sd_ked_bruto <- sqrt(xval_ked$var1.var)
sd_ked_corrigido <- sqrt(xval_ked$var1.var * MSDR)

ic_ked_bruto    <- list(lower = pred_ked - 1.96*sd_ked_bruto,    upper = pred_ked + 1.96*sd_ked_bruto)
ic_ked_corrigido <- list(lower = pred_ked - 1.96*sd_ked_corrigido, upper = pred_ked + 1.96*sd_ked_corrigido)

metricas_ked_extra <- data.frame(
  Modelo = "KED (blocos espaciais, filtrado)",
  CCC = round(ccc_lin(obs_ked, pred_ked), 4),
  Willmott_d = round(willmott_d2(obs_ked, pred_ked), 4),
  NSE = round(nse_calc(obs_ked, pred_ked), 4),
  MSDR_usado = round(MSDR, 4),
  CRPS_medio_bruto = round(mean(crps_gauss(obs_ked, pred_ked, sd_ked_bruto), na.rm = TRUE), 4),
  CRPS_medio_corrigido_MSDR = round(mean(crps_gauss(obs_ked, pred_ked, sd_ked_corrigido), na.rm = TRUE), 4),
  PICP_95_bruto = round(picp_intervalo(obs_ked, ic_ked_bruto$lower, ic_ked_bruto$upper), 4),
  PICP_95_corrigido_MSDR = round(picp_intervalo(obs_ked, ic_ked_corrigido$lower, ic_ked_corrigido$upper), 4)
)
write_csv(metricas_ked_extra, file.path(out_dir, "metricas_01_ked_extra.csv"))
cat("   KED — métricas adicionais:\n")
print(metricas_ked_extra)

# ---- 4. Regression-kriging nos mesmos folds ----
cat("4. Regression-kriging (tendência global por OLS + krigagem do resíduo)...\n")
out_dir <- criar_saida("08_regression_kriging")
dados_sf$.rowid <- seq_len(nrow(dados_sf))

# Tendência e variograma do resíduo são reajustados só com o treino de cada fold

# RK em um fold: tendência e variograma do resíduo ajustados só com o treino
rodar_fold_rk <- function(i) {
  treino <- dados_sf %>% filter(fold_espacial != i)
  teste  <- dados_sf %>% filter(fold_espacial == i)

  modelo_trend <- lm(FORMULA_KED, data = st_drop_geometry(treino))
  treino$residuo <- residuals(modelo_trend)
  pred_trend_teste <- as.numeric(predict(modelo_trend, newdata = st_drop_geometry(teste)))

  vg <- tryCatch(ajustar_variograma_residuo(treino), error = function(e) NULL)
  if (is.null(vg)) return(NULL)
  maxdist_fold <- alcance_pratico_vgm(vg$fit)

  krig_residuo <- tryCatch(
    krige(residuo ~ 1, locations = treino, newdata = teste, model = vg$fit,
          nmax = NMAX_RK, nmin = NMIN_RK, maxdist = maxdist_fold),
    error = function(e) NULL
  )
  if (is.null(krig_residuo)) return(NULL)

  pred_final <- pred_trend_teste + krig_residuo$var1.pred

  data.frame(
    id = teste$.rowid,
    fold = i,
    observed = teste$tmax_media,
    pred_trend = pred_trend_teste,
    pred_residuo = krig_residuo$var1.pred,
    var1.pred = pred_final,
    var1.var = krig_residuo$var1.var,
    residual = teste$tmax_media - pred_final,
    modelo_vgm = vg$nome
  )
}

xval_rk <- purrr::map_dfr(sort(unique(dados_sf$fold_espacial)), rodar_fold_rk)
cat("   N pontos preditos:", nrow(xval_rk), "de", nrow(dados_sf), "\n")

saveRDS(xval_rk, file.path(out_dir, "xval_regression_kriging.rds"))
write_csv(xval_rk, file.path(out_dir, "xval_01_dados_regression_kriging.csv"))

cat("   Modelos de variograma do resíduo escolhidos por fold:\n")
print(table(xval_rk$modelo_vgm))

n_implausivel <- sum(abs(xval_rk$residual) > FILTRO_RESIDUO_IMPLAUSIVEL_C, na.rm = TRUE)
cat(sprintf("   Resíduos implausíveis (>20°C): %d de %d (%.2f%%)\n",
            n_implausivel, nrow(xval_rk), 100*n_implausivel/nrow(xval_rk)))

xval_rk_valido <- xval_rk %>% filter(!is.na(residual), abs(residual) <= FILTRO_RESIDUO_IMPLAUSIVEL_C)

obs_rk  <- xval_rk_valido$observed
pred_rk <- xval_rk_valido$var1.pred
sd_rk   <- sqrt(xval_rk_valido$var1.var)
ic_rk   <- list(lower = pred_rk - 1.96*sd_rk, upper = pred_rk + 1.96*sd_rk)
MSDR_rk   <- mean(xval_rk_valido$residual^2 / xval_rk_valido$var1.var, na.rm = TRUE)
sd_rk_cor <- sqrt(xval_rk_valido$var1.var * MSDR_rk)
ic_rk_cor <- list(lower = pred_rk - 1.96*sd_rk_cor, upper = pred_rk + 1.96*sd_rk_cor)

metricas_rk <- data.frame(
  Modelo = "Regression-Kriging (tendência global + resíduo local)",
  N_usado = nrow(xval_rk_valido),
  ME = round(mean(xval_rk_valido$residual), 4),
  RMSE = round(sqrt(mean(xval_rk_valido$residual^2)), 4),
  MAE = round(mean(abs(xval_rk_valido$residual)), 4),
  MedAE = round(median(abs(xval_rk_valido$residual)), 4),
  R2 = round(cor(obs_rk, pred_rk)^2, 4),
  NSE = round(nse_calc(obs_rk, pred_rk), 4),
  CCC = round(ccc_lin(obs_rk, pred_rk), 4),
  Willmott_d = round(willmott_d2(obs_rk, pred_rk), 4),
  MSDR = round(MSDR_rk, 4),
  CRPS_medio_bruto = round(mean(crps_gauss(obs_rk, pred_rk, sd_rk), na.rm = TRUE), 4),
  CRPS_medio_corrigido_MSDR = round(mean(crps_gauss(obs_rk, pred_rk, sd_rk_cor), na.rm = TRUE), 4),
  PICP_95_bruto = round(picp_intervalo(obs_rk, ic_rk$lower, ic_rk$upper), 4),
  PICP_95_corrigido_MSDR = round(picp_intervalo(obs_rk, ic_rk_cor$lower, ic_rk_cor$upper), 4)
)
write_csv(metricas_rk, file.path(out_dir, "metricas_01_regression_kriging.csv"))
cat("   Métricas do Regression-Kriging:\n")
print(metricas_rk)

# Ajuste final com todos os dados e mapa
cat("   Ajuste final e mapa do RK...\n")

modelo_trend_final <- lm(FORMULA_KED, data = st_drop_geometry(dados_sf))
dados_sf$residuo <- residuals(modelo_trend_final)
vg_final <- ajustar_variograma_residuo(dados_sf)

write_csv(as.data.frame(vg_final$vgm_emp) %>% select(np, dist, gamma) %>% mutate(dist_km = dist/1000),
          file.path(out_dir, "vgm_01_residuo_empirico_pontos.csv"))
saveRDS(vg_final$fit, file.path(out_dir, "modelo_variograma_residuo.rds"))
cat("   Modelo de variograma do resíduo (dados completos):", vg_final$nome, "\n")

# Mesma grade de predição do KED
grid_pred$pred_trend <- as.numeric(predict(modelo_trend_final, newdata = st_drop_geometry(grid_pred)))

maxdist_final <- alcance_pratico_vgm(vg_final$fit)
krig_residuo_grid <- krige(residuo ~ 1, locations = dados_sf, newdata = grid_pred, model = vg_final$fit,
                            nmax = NMAX_RK, nmin = NMIN_RK, maxdist = maxdist_final)

n_na_mapa <- sum(is.na(krig_residuo_grid$var1.pred))
if (n_na_mapa > 0) cat("   ATENÇÃO:", n_na_mapa, "pixels do mapa final sem predição (nmin não atingido).\n")

grid_plot_rk <- grid_pred %>%
  st_transform(4326) %>%
  mutate(lon = st_coordinates(.)[,1], lat = st_coordinates(.)[,2],
         tmax_pred = pred_trend + krig_residuo_grid$var1.pred,
         tmax_var  = krig_residuo_grid$var1.var) %>%
  st_drop_geometry()

write_csv(grid_plot_rk, file.path(out_dir, "krig_grid_resultado_rk.csv"))

p_pred_rk <- ggplot() +
  geom_tile(data = grid_plot_rk, aes(x = lon, y = lat, fill = tmax_pred)) +
  scale_fill_viridis_c(option = "inferno", name = "Mean Tmax (°C)") +
  geom_sf(data = mg_geo, fill = NA, color = "black", linewidth = 0.5) +
  labs(title = "Regression-Kriging (RK) — Predicted Mean Tmax (MG)", x = "Longitude", y = "Latitude") +
  theme_minimal()
ggsave(file.path(out_dir, "krig_02_mapa_predicao_rk.png"), p_pred_rk, width = 10, height = 8, dpi = 600)

# ---- 5. Comparação KED x RK ----
cat("5. Tabela comparativa KED x RK...\n")

ked_basico    <- read_csv(caminho_resultado(DIR_KED, "xval_01_metricas.csv"), show_col_types = FALSE)
ked_extra     <- read_csv(caminho_resultado("07_metricas_adicionais", "metricas_01_ked_extra.csv"), show_col_types = FALSE)

linha_ked <- data.frame(
  Modelo = "KED local (blocos espaciais, filtrado)",
  N_usado = ked_basico$N_usado[1], ME = ked_basico$ME[1], RMSE = ked_basico$RMSE[1],
  MAE = ked_basico$MAE[1], MedAE = ked_basico$MedAE[1], R2 = ked_basico$R2[1],
  NSE = ked_extra$NSE[1], CCC = ked_extra$CCC[1], Willmott_d = ked_extra$Willmott_d[1],
  MSDR = ked_basico$MSDR[1],
  CRPS_medio_bruto = ked_extra$CRPS_medio_bruto[1],
  CRPS_medio_corrigido_MSDR = ked_extra$CRPS_medio_corrigido_MSDR[1],
  PICP_95_bruto = ked_extra$PICP_95_bruto[1],
  PICP_95_corrigido_MSDR = ked_extra$PICP_95_corrigido_MSDR[1]
)

linha_rk <- data.frame(
  Modelo = metricas_rk$Modelo[1],
  N_usado = metricas_rk$N_usado[1], ME = metricas_rk$ME[1], RMSE = metricas_rk$RMSE[1],
  MAE = metricas_rk$MAE[1], MedAE = metricas_rk$MedAE[1], R2 = metricas_rk$R2[1],
  NSE = metricas_rk$NSE[1], CCC = metricas_rk$CCC[1], Willmott_d = metricas_rk$Willmott_d[1],
  MSDR = metricas_rk$MSDR[1],
  CRPS_medio_bruto = metricas_rk$CRPS_medio_bruto[1],
  CRPS_medio_corrigido_MSDR = metricas_rk$CRPS_medio_corrigido_MSDR[1],
  PICP_95_bruto = metricas_rk$PICP_95_bruto[1],
  PICP_95_corrigido_MSDR = metricas_rk$PICP_95_corrigido_MSDR[1]
)

comparacao_2_metodos <- bind_rows(linha_ked, linha_rk)
write_csv(comparacao_2_metodos, file.path(out_dir, "COMPARACAO_FINAL_2_METODOS.csv"))

cat("   Comparação final KED x RK:\n")
print(comparacao_2_metodos)

cat("03b concluído.\n")

# 05b_robustez_validacao.R
# Sensibilidade da validação cruzada: reseleção da fórmula por fold, curva de
# vazamento (validação aleatória e blocos de vários tamanhos), vizinhança do
# KED local, comparação pareada KED x RK e cobertura dos intervalos.
#
# Requer : 03b_predicao_e_validacao.R (folds e CV do KED)
# Saídas : resultados/10_robustez_validacao
# Tempo  : 30 a 90 min

if (!exists("DIR_CODIGO")) DIR_CODIGO <- getwd()
source(file.path(DIR_CODIGO, "00_config.R"))
verificar_pacotes(c("tidyverse", "gstat", "sf", "MASS"))
suppressPackageStartupMessages({
  library(tidyverse)
  library(gstat)
  library(sf)
})

dir_ked <- caminho_resultado(DIR_KED)
out_dir <- criar_saida("10_robustez_validacao")

# ---- 1. Dados, fórmula, variograma do KED e folds de referência ----
cat("1. Carregando dados e objetos do KED...\n")
centro <- readRDS(file.path(dir_ked, "centro_coordenadas.rds"))
dados_sf <- projetar_pontos(readRDS(ARQ_BASE_PERIODO), centro)

fit_ked <- readRDS(file.path(dir_ked, "modelo_selecionado.rds"))
FORMULA <- readRDS(file.path(dir_ked, "formula_ked_selecionada.rds"))
FORMULA_COMPLETA <- tmax_media ~ Xc + Yc + I(Xc^2) + I(Yc^2) + I(Xc * Yc) + altitude + ndvi_media_decada

folds_ref <- readRDS(file.path(dir_ked, "folds_cv.rds"))
stopifnot(nrow(folds_ref) == nrow(dados_sf),
          isTRUE(all.equal(unname(folds_ref$X), unname(dados_sf$X))))
block_size <- folds_ref$block_size[1]
cat(sprintf("   N = %d | bloco de referência = %.0f km | alcance prático KED = %.0f km\n",
            nrow(dados_sf), block_size / 1000, alcance_pratico_vgm(fit_ked) / 1000))

# Métricas de uma CV em uma linha da tabela
resumir <- function(x, nome) bind_cols(data.frame(esquema = nome), metricas_predicao(x$observed, x$var1.pred, x$var1.var))

# ---- 2. RK de referência (mesmos folds do KED) ----
cat("2. RK de referência com os folds espaciais do KED...\n")
rk_base <- rk_cv_folds(dados_sf, FORMULA, folds_ref$fold_espacial)
write_csv(rk_base, file.path(out_dir, "rk_base_cv_pontos.csv"))

# ---- 3. Reseleção da fórmula dentro de cada fold ----
cat("3. RK com fórmula reselecionada por stepAIC dentro de cada fold de treino...\n")
rk_resel <- rk_cv_folds(dados_sf, FORMULA, folds_ref$fold_espacial, formula_completa = FORMULA_COMPLETA)
termos_completos <- paste(attr(terms(FORMULA_COMPLETA), "term.labels"), collapse = " + ")
termos_fold <- rk_resel %>% distinct(fold, termos) %>%
  mutate(igual_ao_modelo_completo = termos == termos_completos)
write_csv(termos_fold, file.path(out_dir, "robustez_A_termos_por_fold.csv"))
tabela_A <- bind_rows(resumir(rk_base, "RK, fórmula fixa (selecionada com todos os dados)"),
                      resumir(rk_resel, "RK, fórmula reselecionada em cada fold"))
write_csv(tabela_A, file.path(out_dir, "robustez_A_formula_fixa_x_reselecionada.csv"))
cat(sprintf("   Folds em que o stepAIC manteve todos os termos: %d de %d\n",
            sum(termos_fold$igual_ao_modelo_completo), nrow(termos_fold)))
print(tabela_A %>% select(esquema, N, RMSE, R2, NSE) %>% mutate(across(where(is.numeric), ~ round(.x, 4))))

# ---- 4. Curva de vazamento: RK sob diferentes esquemas de validação ----
cat("4. RK sob validação aleatória e blocos de tamanhos diferentes...\n")
tamanhos_km <- sort(unique(round(c(25, 50, 100, 150, block_size / 1000, 2 * block_size / 1000))))
esquemas <- c(list(`Aleatória (10 folds)` = folds_ref$fold_aleatorio),
              setNames(lapply(tamanhos_km, function(km) {
                if (abs(km * 1000 - block_size) < 1000) folds_ref$fold_espacial
                else criar_folds_blocos(dados_sf$Xc, dados_sf$Yc, km * 1000, N_FOLDS, SEED_GLOBAL)$fold
              }), sprintf("Blocos de %d km", tamanhos_km)))
tabela_B <- imap_dfr(esquemas, function(folds, nome) {
  cat("   ", nome, "\n")
  rk <- if (identical(folds, folds_ref$fold_espacial)) rk_base else rk_cv_folds(dados_sf, FORMULA, folds)
  resumir(rk, nome)
})
write_csv(tabela_B, file.path(out_dir, "robustez_B_curva_vazamento_rk.csv"))
print(tabela_B %>% select(esquema, N, RMSE, R2, NSE) %>% mutate(across(where(is.numeric), ~ round(.x, 4))))

# ---- 5. Sensibilidade do KED local à vizinhança de busca ----
cat("5. KED local com vizinhanças de busca maiores...\n")
maxd <- alcance_pratico_vgm(fit_ked)
cfgs <- data.frame(nmax = c(40, 80, 160, 240), omax = c(10, 20, 40, 60), nmin = 24)
ked_pred <- list()   # predições guardadas para a comparação pareada (seção 6)
tabela_C <- pmap_dfr(cfgs, function(nmax, omax, nmin) {
  cat(sprintf("   nmax = %d, omax = %d ...\n", nmax, omax))
  kc <- krige.cv(FORMULA, dados_sf, model = fit_ked, nmax = nmax, omax = omax, nmin = nmin,
                 maxdist = maxd, nfold = folds_ref$fold_espacial, debug.level = 0) %>% st_drop_geometry()
  ked_pred[[sprintf("nmax%d", nmax)]] <<- kc
  na <- is.na(kc$residual); impl <- !na & abs(kc$residual) > FILTRO_RESIDUO_IMPLAUSIVEL_C; ok <- !na & !impl
  data.frame(nmax = nmax, omax = omax, nmin = nmin,
             pct_sem_predicao = 100 * mean(na), pct_residuo_implausivel = 100 * mean(impl),
             RMSE_sem_filtro = sqrt(mean(kc$residual^2, na.rm = TRUE)),
             N_usado = sum(ok), RMSE_filtrado = sqrt(mean(kc$residual[ok]^2)),
             NSE_filtrado = nse_calc(kc$observed[ok], kc$var1.pred[ok]),
             R2_filtrado = cor(kc$observed[ok], kc$var1.pred[ok])^2)
})
write_csv(tabela_C, file.path(out_dir, "robustez_C_ked_vizinhanca.csv"))
print(tabela_C %>% mutate(across(where(is.numeric), ~ round(.x, 4))))

# ---- 6. Comparação pareada KED x RK (bootstrap por blocos) ----
cat("6. Diferença pareada de RMSE e NSE (IC 95% por bootstrap de blocos espaciais)...\n")
ked_bruto <- readRDS(file.path(dir_ked, "xval_resultado_ked_ESPACIAL_BRUTO_NAO_FILTRADO.rds")) %>% st_drop_geometry()
stopifnot(nrow(ked_bruto) == nrow(dados_sf), isTRUE(all.equal(ked_bruto$observed, dados_sf$tmax_media)))
ked_pred <- c(list(nmax40_original = ked_bruto), ked_pred)
obs <- dados_sf$tmax_media
rk_pred <- rk_base$var1.pred[match(seq_len(nrow(dados_sf)), rk_base$id)]

tabela_D <- imap_dfr(ked_pred, function(kc, nome) {
  ok <- !is.na(kc$var1.pred) & abs(obs - kc$var1.pred) <= FILTRO_RESIDUO_IMPLAUSIVEL_C & !is.na(rk_pred)
  boot_pareado_blocos(obs[ok], kc$var1.pred[ok], rk_pred[ok], folds_ref$bloco_id[ok], B = 2000, seed = SEED_GLOBAL) %>%
    mutate(ked = nome, n_pontos_comuns = sum(ok),
           metrica = str_replace_all(metrica, c("_a" = "_KED", "_b" = "_RK", "\\(a - b\\)" = "(KED - RK)")))
})
write_csv(tabela_D, file.path(out_dir, "robustez_D_comparacao_pareada_ked_rk.csv"))
print(tabela_D %>% filter(str_detect(metrica, "dif")) %>% mutate(across(where(is.numeric), ~ round(.x, 4))))

# ---- 7. Calibração da incerteza ----
cat("7. Cobertura empírica dos intervalos preditivos...\n")
niveis <- c(0.5, 0.8, 0.9, 0.95)
# Cobertura empírica dos intervalos com variância bruta e corrigida pelo MSDR
cobertura <- function(obs, pred, variancia, nome) {
  ok <- complete.cases(obs, pred, variancia) & abs(obs - pred) <= FILTRO_RESIDUO_IMPLAUSIVEL_C
  msdr <- mean((obs[ok] - pred[ok])^2 / variancia[ok])
  bind_rows(
    data.frame(metodo = nome, variancia = "bruta", nivel = niveis,
               cobertura = sapply(niveis, function(l) picp_nivel(obs[ok], pred[ok], sqrt(variancia[ok]), l))),
    data.frame(metodo = nome, variancia = "corrigida pelo MSDR", nivel = niveis,
               cobertura = sapply(niveis, function(l) picp_nivel(obs[ok], pred[ok], sqrt(variancia[ok] * msdr), l))))
}
tabela_E <- bind_rows(
  cobertura(obs, ked_bruto$var1.pred, ked_bruto$var1.var, "KED local (filtrado)"),
  cobertura(obs, rk_pred, rk_base$var1.var[match(seq_len(nrow(dados_sf)), rk_base$id)], "Regression-kriging"))
write_csv(tabela_E, file.path(out_dir, "robustez_E_calibracao_cobertura.csv"))
print(tabela_E %>% mutate(cobertura = round(cobertura, 4)))

cat("05b concluído.\n")

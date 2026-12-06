# 05a_robustez_temporal.R
# Robustez das tendências e das correlações: pré-branqueamento (TFPW),
# significância de campo (Wilks e permutação), poder do Mann-Kendall,
# bootstrap por blocos espaciais e testes de permutação por mesorregião.
#
# Requer : 04_temporal_e_uso_do_solo.R
# Saídas : resultados/02b_tendencia_robustez e 09_robustez_correlacoes
# Ajustes: GEO_N_PERM (padrão 999) e GEO_B_BOOT (padrão 1000)

if (!exists("DIR_CODIGO")) DIR_CODIGO <- getwd()
source(file.path(DIR_CODIGO, "00_config.R"))
suppressPackageStartupMessages(library(tidyverse))

out_dir <- criar_saida("02b_tendencia_robustez")
N_PERM <- as.integer(Sys.getenv("GEO_N_PERM", unset = "999"))   # permutações do teste de campo

# ---- 1. Painel anual ----
cat("1. Carregando painel anual...\n")
painel <- readRDS(ARQ_BASE_ANUAL)
anos <- sort(unique(painel$ano))
n_anos <- length(anos)

# Painel no formato pixel x ano para uma variável
para_matriz <- function(var) {
  w <- painel %>% select(lon, lat, ano, all_of(var)) %>%
    pivot_wider(names_from = ano, values_from = all_of(var), names_prefix = "ano_")
  list(coords = w %>% select(lon, lat), mat = as.matrix(w %>% select(starts_with("ano_"))))
}
tm <- para_matriz("tmax_media")
nd <- para_matriz("ndvi_media_ano")
stopifnot(all(tm$coords$lon == nd$coords$lon), all(tm$coords$lat == nd$coords$lat))

# ---- 2. Mann-Kendall, IC de Sen, TFPW, FDR e significância de campo ----
Sxx <- n_anos * (n_anos^2 - 1) / 12   # soma de quadrados de t para a MDT analítica

# Todas as estatísticas de tendência de uma variável (resumo, por pixel e série estadual)
analisar <- function(mat, nome) {
  cat(sprintf("2. [%s] Mann-Kendall, IC de Sen, TFPW e FDR...\n", nome))
  base <- mk_sen_matriz(mat, anos)
  tf   <- mk_tfpw(mat, anos)
  fdr_b  <- fdr_bh(base$mk_p)
  fdr_tf <- fdr_bh(tf$mk_p_tfpw)
  wilks_b  <- significancia_campo_wilks(base$mk_p)
  wilks_tf <- significancia_campo_wilks(tf$mk_p_tfpw)

  cat(sprintf("   [%s] Permutação de campo (%d permutações)...\n", nome, N_PERM))
  pc <- perm_campo_mk(mat, alfa = 0.05, B = N_PERM, seed = SEED_GLOBAL)

  sigma_res <- apply(mat - outer(base$sen_slope, anos), 1, function(x) stats::sd(x - median(x, na.rm = TRUE), na.rm = TRUE))
  mdt80 <- (stats::qnorm(0.975) + stats::qnorm(0.80)) * sigma_res / sqrt(Sxx)

  serie <- colMeans(mat, na.rm = TRUE)
  sm <- mk_sen_matriz(matrix(serie, nrow = 1), anos)
  ols <- stats::lm(serie ~ anos)
  ols_ci <- stats::confint(ols)["anos", ]

  resumo <- data.frame(
    Variavel = nome,
    N_pixels = nrow(mat),
    Pct_sig_bruto_p05 = 100 * mean(base$mk_p < 0.05, na.rm = TRUE),
    Pct_sig_FDR_BH_q05 = 100 * mean(fdr_b$rejeita, na.rm = TRUE),
    Pct_sig_TFPW_bruto = 100 * mean(tf$mk_p_tfpw < 0.05, na.rm = TRUE),
    Pct_sig_TFPW_FDR = 100 * mean(fdr_tf$rejeita, na.rm = TRUE),
    Pct_pixels_com_prebranqueamento = 100 * mean(tf$prebranqueado, na.rm = TRUE),
    r1_mediano = median(tf$r1, na.rm = TRUE),
    Pct_pixels_com_empates = 100 * mean(base$tem_empates),
    Pct_IC95_Sen_exclui_zero = 100 * mean(base$sen_lo > 0 | base$sen_hi < 0, na.rm = TRUE),
    Campo_significativo_Wilks = wilks_b$campo_significativo,
    Campo_significativo_Wilks_TFPW = wilks_tf$campo_significativo,
    Frac_observada_bruta = pc$frac_observada,
    Frac_nula_q95_permutacao = pc$nulo_q95,
    P_campo_permutacao = pc$p_campo,
    Sen_mediano_por_ano = median(base$sen_slope, na.rm = TRUE),
    Sigma_residual_mediano = median(sigma_res, na.rm = TRUE),
    MDT80_analitica_mediana = median(mdt80, na.rm = TRUE),
    Pct_pixels_com_abs_sen_maior_MDT80 = 100 * mean(abs(base$sen_slope) >= mdt80, na.rm = TRUE),
    Serie_estadual_sen_por_ano = sm$sen_slope, Serie_estadual_sen_lo = sm$sen_lo,
    Serie_estadual_sen_hi = sm$sen_hi, Serie_estadual_mk_p = sm$mk_p,
    Serie_estadual_ols_por_ano = unname(coef(ols)["anos"]),
    Serie_estadual_ols_ic_lo = unname(ols_ci[1]), Serie_estadual_ols_ic_hi = unname(ols_ci[2])
  )

  pixel <- data.frame(base %>% select(sen_slope, sen_lo, sen_hi, mk_p),
                      mk_p_tfpw = tf$mk_p_tfpw, r1 = tf$r1, prebranqueado = tf$prebranqueado,
                      q_bh = fdr_b$q, q_bh_tfpw = fdr_tf$q,
                      sigma_res = sigma_res, mdt80_analitica = mdt80)
  names(pixel) <- paste0(names(pixel), "_", tolower(nome))
  list(resumo = resumo, pixel = pixel, serie = data.frame(ano = anos, media = serie, variavel = nome),
       perm = pc, sigma_med = median(sigma_res, na.rm = TRUE),
       phi = max(0, median(tf$r1, na.rm = TRUE)), sen_med = median(base$sen_slope, na.rm = TRUE))
}

res_tmax <- analisar(tm$mat, "Tmax")
res_ndvi <- analisar(nd$mat, "NDVI")

# ---- 3. Poder do teste por simulação (Tmax) ----
cat(sprintf("3. Curva de poder do Mann-Kendall (n = %d) para o sigma residual mediano da Tmax...\n", n_anos))
incl <- seq(0, 0.15, by = 0.005)
curva <- bind_rows(
  data.frame(inclinacao = incl, poder = poder_mk_sim(res_tmax$sigma_med, incl, n = n_anos, phi = 0, seed = SEED_GLOBAL),
             cenario = "Independent residuals"),
  data.frame(inclinacao = incl, poder = poder_mk_sim(res_tmax$sigma_med, incl, n = n_anos, phi = res_tmax$phi, seed = SEED_GLOBAL),
             cenario = sprintf("AR(1) with phi = %.2f (median r1)", res_tmax$phi))
)
mdt_sim <- curva %>% group_by(cenario) %>%
  summarise(MDT80_simulada = inclinacao_minima_detectavel(inclinacao, poder, 0.8), .groups = "drop")
write_csv(curva, file.path(out_dir, "robustez_03_curva_poder_tmax.csv"))
write_csv(mdt_sim, file.path(out_dir, "robustez_03b_mdt80_simulada_tmax.csv"))

p_poder <- ggplot(curva, aes(inclinacao, poder, colour = cenario)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0.8, linetype = "dashed") +
  geom_vline(xintercept = res_tmax$sen_med, linetype = "dotted") +
  annotate("text", x = res_tmax$sen_med, y = 0.05, hjust = -0.1, size = 3.3,
           label = sprintf("Median Sen = %.3f °C/year", res_tmax$sen_med)) +
  labs(x = "True Slope (°C/year)", y = "Mann-Kendall Test Power (α = 0.05)", colour = NULL,
       title = sprintf("Statistical Power for n = %d Years and Residual σ = %.2f °C", n_anos, res_tmax$sigma_med)) +
  theme_minimal() + theme(legend.position = "bottom")
ggsave(file.path(out_dir, "robustez_04_curva_poder_tmax.png"), p_poder, width = 8, height = 5.5, dpi = 300)

nulo_df <- bind_rows(data.frame(frac = res_tmax$perm$frac_nula * 100, variavel = "Tmax", obs = res_tmax$perm$frac_observada * 100),
                     data.frame(frac = res_ndvi$perm$frac_nula * 100, variavel = "NDVI", obs = res_ndvi$perm$frac_observada * 100))
p_nulo <- ggplot(nulo_df, aes(frac)) + geom_histogram(bins = 40, fill = "grey70") +
  geom_vline(aes(xintercept = obs), colour = "firebrick", linewidth = 1) +
  facet_wrap(~variavel, scales = "free") +
  labs(x = "% of Area with p < 0.05 under Year Permutations", y = "Frequency",
       title = "Null Distribution of Field-Significant Fraction (Red Line = Observed)") + theme_minimal()
ggsave(file.path(out_dir, "robustez_05_nulo_permutacao_campo.png"), p_nulo, width = 9, height = 4.5, dpi = 300)

# ---- 4. Saídas ----
resumo <- bind_rows(res_tmax$resumo, res_ndvi$resumo)
write_csv(resumo, file.path(out_dir, "robustez_00_resumo.csv"))
write_csv(bind_cols(tm$coords, res_tmax$pixel, res_ndvi$pixel), file.path(out_dir, "robustez_01_pixel.csv"))
write_csv(bind_rows(res_tmax$serie, res_ndvi$serie), file.path(out_dir, "robustez_02_serie_media_estadual.csv"))

cat("   Resumo (Tmax e NDVI):\n")
print(t(resumo %>% mutate(across(where(is.numeric), ~ round(.x, 4)))))

# ---- 5. Correlação das tendências com bootstrap por blocos espaciais ----
out_dir <- criar_saida("09_robustez_correlacoes")
B_BLOCOS <- as.integer(Sys.getenv("GEO_B_BOOT", unset = "1000"))
cat("5. Correlação NDVI x Tmax (tendências) com bootstrap por blocos espaciais...\n")
tend_pixel <- read_csv(caminho_resultado(DIR_TENDENCIA, "tendencia_01_sen_mk_por_pixel.csv"), show_col_types = FALSE)
dados_decada <- readRDS(ARQ_BASE_PERIODO)

base <- tend_pixel %>%
  inner_join(dados_decada %>% select(lon, lat, altitude), by = c("lon", "lat")) %>%
  filter(!is.na(sen_slope_ndvi), !is.na(sen_slope_tmax), !is.na(altitude))

tabela_A <- map_dfr(c(1, 2, 3), function(graus) {
  bloco <- paste(floor(base$lon / graus), floor(base$lat / graus))
  bruta  <- boot_blocos_correlacao(base$sen_slope_ndvi, base$sen_slope_tmax, bloco, B = B_BLOCOS, seed = SEED_GLOBAL)
  parcial <- boot_blocos_correlacao(base$sen_slope_ndvi, base$sen_slope_tmax, bloco, z = base$altitude,
                                    B = B_BLOCOS, seed = SEED_GLOBAL)
  bind_rows(
    data.frame(correlacao = "Spearman bruta", bloco_graus = graus, n_blocos = bruta$n_blocos,
               rho = bruta$estimativa, ic_lo = bruta$ic95[1], ic_hi = bruta$ic95[2]),
    data.frame(correlacao = "Spearman parcial (altitude)", bloco_graus = graus, n_blocos = parcial$n_blocos,
               rho = parcial$estimativa, ic_lo = parcial$ic95[1], ic_hi = parcial$ic95[2]))
}) %>% mutate(n_pixels = nrow(base))
write_csv(tabela_A, file.path(out_dir, "robustez_A_correlacao_pixel_bootstrap_blocos.csv"))
cat("   IC 95% por bootstrap de blocos (blocos de 1, 2 e 3 graus):\n"); print(tabela_A)

# ---- 6. Correlações por mesorregião (n = 12) ----
cat("6. Correlações Δuso x ΔTmax por mesorregião (n = 12)...\n")
caminho_cor <- caminho_resultado(DIR_COMPLEMENTARES, "correl_01_delta_tendencia_tmax_delta_uso_meso.csv")
if (!file.exists(caminho_cor)) stop("Rode 04_temporal_e_uso_do_solo.R antes (gera ", caminho_cor, ")")
cor_df <- read_csv(caminho_cor, show_col_types = FALSE)

tabela_B <- estatisticas_correlacao_meso(cor_df, B_boot = 5000, B_perm = 20000, seed = SEED_GLOBAL) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))
write_csv(tabela_B, file.path(out_dir, "robustez_B_correlacao_mesorregiao.csv"))
print(tabela_B)

cat("05a concluído.\n")

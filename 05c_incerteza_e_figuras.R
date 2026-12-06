# 05c_incerteza_e_figuras.R
# Incerteza e figuras finais: mapas do erro-padrão e do IC 95% (variância de
# krigagem corrigida pelo MSDR), diagnósticos e variograma dos resíduos da
# validação cruzada e mapa de isotermas da tendência de 16 anos.
#
# Requer : 03b_predicao_e_validacao.R e 04_temporal_e_uso_do_solo.R
# Saídas : resultados/05_analises_complementares e 09_mapa_isotermas

if (!exists("DIR_CODIGO")) DIR_CODIGO <- getwd()
source(file.path(DIR_CODIGO, "00_config.R"))

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(gstat)
  library(moments)
  library(patchwork)
  library(viridis)
  library(metR)
})

out_dir <- criar_saida(DIR_COMPLEMENTARES)

# CV em blocos espaciais (já filtrada); pontos sem predição ficam de fora
xval <- readRDS(caminho_resultado(DIR_KED, "xval_resultado_ked_ESPACIAL.rds"))
cat("Pontos sem predição removidos dos diagnósticos:", sum(is.na(xval$residual)), "\n")
xval <- xval[!is.na(xval$residual), ]
MSDR <- read_csv(caminho_resultado(DIR_KED, "xval_01_metricas.csv"), show_col_types = FALSE)$MSDR[1]
cat("MSDR (validação cruzada em blocos espaciais):", MSDR, "\n")

grid_plot <- read_csv(caminho_resultado(DIR_KED, "krig_grid_resultado.csv"), show_col_types = FALSE)
mg_geo <- obter_mg_uf(4326)

# ---- 1. Mapa de incerteza (variância corrigida pelo MSDR) ----
cat("1. Mapa de incerteza (com MSDR da CV espacial)...\n")

grid_plot <- grid_plot %>%
  mutate(
    sd_krig       = sqrt(tmax_var),
    var_corrigida = tmax_var * MSDR,
    sd_corrigida  = sqrt(var_corrigida),
    ic95_half     = 1.96 * sd_corrigida
  )

p_var <- ggplot(grid_plot, aes(x = lon, y = lat, fill = sd_corrigida)) +
  geom_tile() +
  scale_fill_viridis_c(option = "magma", name = "Standard Error (°C)", direction = -1) +
  geom_sf(data = mg_geo, fill = NA, color = "white", linewidth = 0.4, inherit.aes = FALSE) +
  labs(title = "Kriging Standard Error (MSDR-Corrected)", x = "Longitude", y = "Latitude") +
  theme_minimal(base_size = 12) + theme(legend.position = "right")
ggsave(file.path(out_dir, "incert_01_mapa_desvio_padrao_corrigido.png"), p_var, width = 10, height = 8, dpi = 600)

p_ic <- ggplot(grid_plot, aes(x = lon, y = lat, fill = ic95_half)) +
  geom_tile() +
  scale_fill_viridis_c(option = "mako", name = "±95% CI (°C)", direction = -1) +
  geom_sf(data = mg_geo, fill = NA, color = "white", linewidth = 0.4, inherit.aes = FALSE) +
  labs(title = "95% Prediction Interval Half-Width (1.96 × SE_corr)", x = "Longitude", y = "Latitude") +
  theme_minimal(base_size = 12) + theme(legend.position = "right")
ggsave(file.path(out_dir, "incert_02_mapa_ic95.png"), p_ic, width = 10, height = 8, dpi = 600)

resumo_incert <- grid_plot %>%
  summarise(sd_krig_min = round(min(sd_krig), 4), sd_krig_mediana = round(median(sd_krig), 4), sd_krig_max = round(max(sd_krig), 4),
            sd_corr_min = round(min(sd_corrigida), 4), sd_corr_mediana = round(median(sd_corrigida), 4), sd_corr_max = round(max(sd_corrigida), 4),
            ic95_mediana = round(median(ic95_half), 4), ic95_max = round(max(ic95_half), 4))
write_csv(resumo_incert, file.path(out_dir, "incert_03_resumo_incerteza.csv"))

write_csv(grid_plot %>% select(lon, lat, tmax_pred, tmax_var, sd_krig, var_corrigida, sd_corrigida, ic95_half),
          file.path(out_dir, "incert_04_grid_completo_pixel_a_pixel.csv"))

# ---- 2. Diagnósticos da validação cruzada ----
cat("2. Diagnósticos da validação cruzada (blocos espaciais)...\n")

xval_df <- xval %>% st_drop_geometry() %>% mutate(residuo_std = residual / sqrt(var1.var))

lim <- range(c(xval_df$observed, xval_df$var1.pred))
p_obs_pred <- ggplot(xval_df, aes(x = var1.pred, y = observed)) +
  geom_point(alpha = 0.15, size = 0.5, color = "steelblue") +
  geom_abline(slope = 1, intercept = 0, color = "firebrick", linewidth = 0.9) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed", linewidth = 0.7) +
  coord_equal(xlim = lim, ylim = lim) +
  labs(title = "Observed vs. Predicted", x = "Predicted Tmax (°C)", y = "Observed Tmax (°C)") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "xval_02_observado_predito.png"), p_obs_pred, width = 7, height = 7, dpi = 600)

p_hist_resid <- ggplot(xval_df, aes(x = residual)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40, fill = "steelblue", color = "white", alpha = 0.8) +
  geom_density(color = "firebrick", linewidth = 1) +
  stat_function(fun = dnorm, args = list(mean = mean(xval_df$residual), sd = sd(xval_df$residual)),
                color = "black", linetype = "dashed", linewidth = 0.8) +
  labs(title = "Histogram of Residuals", x = "Residual (°C)", y = "Density") + theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "xval_03_histograma_residuos.png"), p_hist_resid, width = 7, height = 5, dpi = 600)

p_qq_resid <- ggplot(xval_df, aes(sample = residual)) +
  stat_qq(color = "steelblue", size = 0.6, alpha = 0.5) +
  stat_qq_line(color = "firebrick", linewidth = 0.9) +
  labs(title = "Normal Q-Q Plot", x = "Theoretical Quantiles (Normal)", y = "Sample Quantiles (Residuals)") + theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "xval_04_qqplot_residuos.png"), p_qq_resid, width = 6, height = 6, dpi = 600)

write_csv(xval_df %>% select(observed, var1.pred, residual, var1.var, residuo_std),
          file.path(out_dir, "xval_08_dados_completos_diagnostico.csv"))

p_diag_painel <- (p_obs_pred | (p_hist_resid / p_qq_resid)) +
  plot_layout(widths = c(1, 1)) +
  plot_annotation(title = "Cross-Validation Diagnostic Panel (Spatial Blocks)",
                  theme = theme(plot.title = element_text(size = 14, face = "bold")))
ggsave(file.path(out_dir, "xval_05_painel_diagnostico.png"), p_diag_painel, width = 14, height = 7, dpi = 600)

metricas_xval <- data.frame(
  Metrica = c("N", "ME", "RMSE", "MAE", "MAE/RMSE", "MSDR", "R²", "Assimetria_residuos", "Curtose_residuos",
              "Resíduo_mín", "Resíduo_máx", "DP_residuos"),
  Valor = c(nrow(xval_df), round(mean(xval_df$residual), 5), round(sqrt(mean(xval_df$residual^2)), 4),
            round(mean(abs(xval_df$residual)), 4), round(mean(abs(xval_df$residual)) / sqrt(mean(xval_df$residual^2)), 4),
            round(mean(xval_df$residual^2 / xval_df$var1.var), 4), round(cor(xval_df$observed, xval_df$var1.pred)^2, 4),
            round(skewness(xval_df$residual), 4), round(kurtosis(xval_df$residual), 4),
            round(min(xval_df$residual), 4), round(max(xval_df$residual), 4), round(sd(xval_df$residual), 4))
)
write_csv(metricas_xval, file.path(out_dir, "xval_06_metricas_completas.csv"))

ks_result <- ks.test(xval_df$residual, "pnorm", mean = mean(xval_df$residual), sd = sd(xval_df$residual))
ks_df <- data.frame(Teste = "Kolmogorov-Smirnov (normalidade dos resíduos)",
                     Estatistica = round(ks_result$statistic, 5), p_valor = round(ks_result$p.value, 6),
                     Conclusao = ifelse(ks_result$p.value < 0.05, "Rejeita normalidade (p < 0,05)", "Não rejeita normalidade (p >= 0,05)"))
write_csv(ks_df, file.path(out_dir, "xval_07_teste_normalidade_residuos.csv"))

# ---- 3. Variograma dos resíduos da validação cruzada ----
cat("3. Variograma dos resíduos da validação cruzada...\n")

xval_sf <- xval %>% mutate(residuo = residual)
vgm_resid <- variogram(residuo ~ 1, data = xval_sf, cutoff = 350000, width = 25000)
patamar_ref <- var(xval_df$residual)

p_vgm_resid <- ggplot() +
  geom_hline(yintercept = patamar_ref, linetype = "dashed", color = "gray50", linewidth = 0.7) +
  geom_point(data = vgm_resid, aes(x = dist/1000, y = gamma), size = 2.5, color = "steelblue", alpha = 0.85) +
  annotate("text", x = max(vgm_resid$dist/1000) * 0.75, y = patamar_ref * 1.05,
           label = paste0("Theoretical sill: ", round(patamar_ref, 4), " (°C)²"), size = 3.5, color = "gray40") +
  labs(title = "Semivariogram of Cross-Validation Residuals", x = "Distance (km)", y = "Residual Semivariance (γ)") +
  theme_minimal(base_size = 12)
ggsave(file.path(out_dir, "resid_01_variograma_residuos_xval.png"), p_vgm_resid, width = 9, height = 6, dpi = 600)
write_csv(vgm_resid %>% mutate(dist_km = dist/1000), file.path(out_dir, "resid_02_variograma_residuos_dados.csv"))

# ---- 4. Mapa de isotermas da tendência acumulada ----
cat("4. Mapa de isotermas da tendência acumulada...\n")
out_dir <- criar_saida("09_mapa_isotermas")
tendencia <- read_csv(caminho_resultado(DIR_TENDENCIA, "tendencia_01_sen_mk_por_pixel.csv"), show_col_types = FALSE)

# A suavização por loess serve só para desenhar as curvas de nível; o fundo
# mostra os valores de cada pixel
cat("   Suavizando o campo de tendência (loess) para as curvas de nível...\n")
modelo_suave <- loess(tendencia_total_16anos ~ lon + lat, data = tendencia, span = 0.15)
tendencia$tendencia_suave <- predict(modelo_suave)

cat("   Gerando mapa de isotermas...\n")

p_isotermas <- ggplot(tendencia, aes(x = lon, y = lat)) +
  geom_tile(aes(fill = tendencia_total_16anos)) +
  geom_contour(aes(z = tendencia_suave), binwidth = 0.05, color = "white", alpha = 0.5) +
  geom_text_contour(aes(z = tendencia_suave), binwidth = 0.05, color = "white", size = 2.7) +
  geom_sf(data = mg_geo, fill = NA, color = "black", linewidth = 0.3, inherit.aes = FALSE) +
  scale_fill_viridis_c(option = "viridis", name = "Cumulative\nΔTmax\n2010-2025 (°C)") +
  theme_minimal() +
  theme(panel.background = element_rect(fill = "white"), panel.grid = element_blank()) +
  labs(title = "Isotherms of Maximum Temperature Trend — Minas Gerais",
       subtitle = "16-Year Trend (Sen's Slope, 2010-2025); Contour Labels in Cumulative °C",
       x = "Longitude", y = "Latitude")

ggsave(file.path(out_dir, "MAPA_ISOTERMAS_TENDENCIA_16ANOS.png"),
       p_isotermas, width = 10, height = 8, dpi = 600)

cat("05c concluído.\n")

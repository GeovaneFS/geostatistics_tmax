# 03a_estrutura_espacial.R
# Estrutura espacial da Tmax média de 2010-2025: estatísticas descritivas,
# correlações com altitude e NDVI, seleção da tendência por stepAIC, VIF,
# variografia (cinco modelos) e anisotropia.
#
# Entrada: dados_tratados/base_temp_periodo_com_altNDVI.rds
# Saídas : resultados/01_tmax_media_decada (fórmula, variograma, centro das
#          coordenadas) e resultados/05_analises_complementares (anisotropia)

if (!exists("DIR_CODIGO")) DIR_CODIGO <- getwd()
source(file.path(DIR_CODIGO, "00_config.R"))

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(gstat)
  library(moments)
  library(patchwork)
  library(viridis)
})

out_dir <- criar_saida(DIR_KED)

# ---- 1. Base do período e coordenadas centralizadas ----
cat("1. Carregando a base do período...\n")
dados_decada <- readRDS(ARQ_BASE_PERIODO)
cat("   Pixels:", nrow(dados_decada), "\n")

# Coordenadas centralizadas evitam instabilidade numérica nos termos quadráticos
dados_sf <- projetar_pontos(dados_decada)
X_centro <- mean(dados_sf$X)
Y_centro <- mean(dados_sf$Y)
saveRDS(c(X_centro = X_centro, Y_centro = Y_centro), file.path(out_dir, "centro_coordenadas.rds"))
dados_sf <- dados_sf %>% mutate(Xc = X - X_centro, Yc = Y - Y_centro)

# ---- 2. Superfície de tendência (stepAIC) e multicolinearidade ----
# A seleção usa OLS e ignora a autocorrelação dos resíduos (aproximação usual
# em regression-kriging); a fórmula é avaliada depois pela validação cruzada.
cat("2. Selecionando fórmula de tendência via stepAIC...\n")

modelo_completo <- lm(tmax_media ~ Xc + Yc + I(Xc^2) + I(Yc^2) + I(Xc*Yc) + altitude + ndvi_media_decada,
                       data = st_drop_geometry(dados_sf))
modelo_stepAIC <- MASS::stepAIC(modelo_completo, direction = "both", trace = FALSE)

comparacao_trend <- data.frame(
  Modelo = c("Completo (2ª ordem, ponto de partida)", "Selecionado por stepAIC"),
  Formula = c(paste(deparse(formula(modelo_completo)), collapse = " "),
              paste(deparse(formula(modelo_stepAIC)), collapse = " ")),
  AIC = c(AIC(modelo_completo), AIC(modelo_stepAIC)),
  R2_ajustado = c(summary(modelo_completo)$adj.r.squared, summary(modelo_stepAIC)$adj.r.squared),
  N_parametros = c(length(coef(modelo_completo)), length(coef(modelo_stepAIC)))
)
write_csv(comparacao_trend, file.path(out_dir, "trend_00_selecao_formula_stepAIC.csv"))
cat("   Comparação completo x stepAIC:\n")
print(comparacao_trend)

termos_selecionados <- attr(terms(modelo_stepAIC), "term.labels")
FORMULA_KED <- reformulate(termos_selecionados, response = "tmax_media")
cat("   FORMULA_KED final (usada na variografia, CV e krigagem):\n")
print(FORMULA_KED)

saveRDS(FORMULA_KED, file.path(out_dir, "formula_ked_selecionada.rds"))

cat("   Calculando VIF da superfície de deriva...\n")
# VIF de cada termo da tendência (regressão de cada termo contra os demais)
vif_manual <- function(formula, data) {
  X_mat <- model.matrix(formula, data)[, -1, drop = FALSE]
  vifs <- sapply(colnames(X_mat), function(v) {
    outros <- setdiff(colnames(X_mat), v)
    f <- as.formula(paste(v, "~", paste(outros, collapse = " + ")))
    r2 <- summary(lm(f, data = as.data.frame(X_mat)))$r.squared
    1 / (1 - r2)
  })
  data.frame(Variavel = names(vifs), VIF = round(vifs, 2)) %>% arrange(desc(VIF))
}
vif_tab <- vif_manual(FORMULA_KED, st_drop_geometry(dados_sf))
write_csv(vif_tab, file.path(out_dir, "diag_00_vif_deriva.csv"))
cat("   VIF da superfície de deriva (>10 indica colinearidade preocupante):\n")
print(vif_tab)

# ---- 3. Análise exploratória ----
cat("3. Análise exploratória...\n")

desc <- data.frame(
  Metrica = c("N","Mínimo","Q1","Mediana","Média","Q3",
              "Máximo","DP","Assimetria","Curtose"),
  Tmax_Media = c(nrow(dados_decada),
                 round(min(dados_decada$tmax_media), 2),
                 round(quantile(dados_decada$tmax_media,0.25), 2),
                 round(median(dados_decada$tmax_media), 2),
                 round(mean(dados_decada$tmax_media), 2),
                 round(quantile(dados_decada$tmax_media,0.75), 2),
                 round(max(dados_decada$tmax_media), 2),
                 round(sd(dados_decada$tmax_media), 2),
                 round(skewness(dados_decada$tmax_media), 3),
                 round(kurtosis(dados_decada$tmax_media), 3)
  ),
  Altitude = c(nrow(dados_decada),
               round(min(dados_decada$altitude), 2),
               round(quantile(dados_decada$altitude,0.25), 2),
               round(median(dados_decada$altitude), 2),
               round(mean(dados_decada$altitude), 2),
               round(quantile(dados_decada$altitude,0.75), 2),
               round(max(dados_decada$altitude), 2),
               round(sd(dados_decada$altitude), 2),
               round(skewness(dados_decada$altitude), 3),
               round(kurtosis(dados_decada$altitude), 3)
  ),
  NDVI     = c(nrow(dados_decada),
               round(min(dados_decada$ndvi_media_decada), 3),
               round(quantile(dados_decada$ndvi_media_decada,0.25), 3),
               round(median(dados_decada$ndvi_media_decada), 3),
               round(mean(dados_decada$ndvi_media_decada), 3),
               round(quantile(dados_decada$ndvi_media_decada,0.75), 3),
               round(max(dados_decada$ndvi_media_decada), 3),
               round(sd(dados_decada$ndvi_media_decada), 3),
               round(skewness(dados_decada$ndvi_media_decada), 3),
               round(kurtosis(dados_decada$ndvi_media_decada), 3)
  )
)
write_csv(desc, file.path(out_dir, "expl_01_estatisticas_descritivas.csv"))

dados_decada$faixa_lat <- cut(dados_decada$lat, breaks=5,
                              labels=c("South","South-Central","Central","North-Central","North"))

p1 <- ggplot(dados_decada, aes(x=lon, y=lat, color=tmax_media)) +
  geom_point(alpha=0.4, size=0.6) +
  scale_color_viridis_c(option = "inferno", name="Mean Tmax (°C)") +
  labs(title="Spatial Distribution: Mean Tmax", x="Longitude", y="Latitude") +
  theme_minimal()

p2 <- ggplot(dados_decada, aes(x=tmax_media)) +
  geom_histogram(aes(y=after_stat(density)), fill="firebrick", color="white", bins=35, alpha=0.8) +
  geom_density(color="black", linewidth=1) +
  geom_vline(aes(xintercept=mean(tmax_media)), linetype="dashed", linewidth=1) +
  labs(title="Frequency Distribution",
       subtitle=paste("Overall Mean:", round(mean(dados_decada$tmax_media),1), "°C"),
       x="Mean Tmax (°C)", y="Density") +
  theme_minimal()

p3 <- ggplot(dados_decada, aes(sample=tmax_media)) +
  stat_qq(color="firebrick", size=0.6, alpha=0.5) +
  stat_qq_line(color="black") +
  labs(title="Normal Q-Q Plot: Mean Tmax", x="Theoretical Quantiles", y="Sample Quantiles") +
  theme_minimal()

p4 <- ggplot(dados_decada, aes(x=faixa_lat, y=tmax_media, fill=faixa_lat)) +
  geom_boxplot(show.legend=FALSE, color="gray20", outlier.size = 0.5, alpha=0.8) +
  scale_fill_viridis_d(option = "magma") +
  labs(title="Mean Tmax by Latitudinal Zone", x="Latitudinal Zone (South -> North)", y="Mean Tmax (°C)") +
  theme_minimal()

painel <- (p1 + p2) / (p3 + p4) +
  plot_annotation(title="Exploratory Analysis: Mean Maximum Temperature — Minas Gerais",
                  subtitle="Study Period: 2010–2025 | CHIRTS-ERA5 5 km",
                  theme = theme(plot.title = element_text(size = 16, face = "bold")))

ggsave(file.path(out_dir, "expl_02_4paineis_tmax_media.png"), painel, width = 12, height = 10, dpi=600)

resumo_faixa_lat <- dados_decada %>%
  group_by(faixa_lat) %>%
  summarise(N = n(), Tmax_media = round(mean(tmax_media),2), Tmax_mediana = round(median(tmax_media),2),
            Tmax_Q1 = round(quantile(tmax_media,0.25),2), Tmax_Q3 = round(quantile(tmax_media,0.75),2),
            Tmax_DP = round(sd(tmax_media),2), .groups = "drop")
write_csv(resumo_faixa_lat, file.path(out_dir, "expl_02b_resumo_faixa_latitudinal.csv"))

p_alt <- ggplot(dados_decada, aes(x=altitude, y=tmax_media)) +
  geom_point(alpha=0.15, size=0.6, color="#D55E00") +
  geom_smooth(method="lm", se=TRUE, color="black") +
  labs(title="Correlation: Tmax vs. Elevation", x="Elevation (m)", y="Mean Tmax (°C)") +
  theme_minimal()

p_ndvi <- ggplot(dados_decada, aes(x=ndvi_media_decada, y=tmax_media)) +
  geom_point(alpha=0.15, size=0.6, color="#0072B2") +
  geom_smooth(method="lm", se=TRUE, color="black") +
  labs(title="Correlation: Tmax vs. NDVI", x="Mean NDVI, 2010-2025", y="Mean Tmax (°C)") +
  theme_minimal()

painel_correlacao <- p_alt + p_ndvi
ggsave(file.path(out_dir, "expl_03_correlacao_derivais.png"), painel_correlacao, width=12, height=6, dpi=600)

correlacoes_expl <- data.frame(
  Par = c("Tmax x Altitude", "Tmax x NDVI"),
  Pearson  = c(round(cor(dados_decada$tmax_media, dados_decada$altitude, use="complete.obs"), 4),
               round(cor(dados_decada$tmax_media, dados_decada$ndvi_media_decada, use="complete.obs"), 4)),
  Spearman = c(round(cor(dados_decada$tmax_media, dados_decada$altitude, method="spearman", use="complete.obs"), 4),
               round(cor(dados_decada$tmax_media, dados_decada$ndvi_media_decada, method="spearman", use="complete.obs"), 4)),
  N = nrow(dados_decada)
)
write_csv(correlacoes_expl, file.path(out_dir, "expl_03b_correlacoes_pearson_spearman.csv"))
cat("   Correlações Tmax x Altitude/NDVI:\n")
print(correlacoes_expl)

# ---- 4. Variografia dos resíduos da tendência ----
cat("4. Iniciando Variografia KED...\n")

vgm_emp <- variogram(FORMULA_KED, data=dados_sf, cutoff=350000, width=20000)

sill_inicial   <- max(vgm_emp$gamma)
nugget_inicial <- min(vgm_emp$gamma)
psill_inicial  <- sill_inicial - nugget_inicial
RANGE_ESTIMADO <- 150000

resultados_fit <- map_dfr(MODELOS_VARIOGRAMA, function(m) {
  tryCatch({
    vgm_init <- if (!is.null(m$kappa)) {
      vgm(psill = psill_inicial, model = m$model, range = RANGE_ESTIMADO, nugget = nugget_inicial, kappa = m$kappa)
    } else {
      vgm(psill = psill_inicial, model = m$model, range = RANGE_ESTIMADO, nugget = nugget_inicial)
    }
    fit    <- fit.variogram(vgm_emp, vgm_init, fit.method = 7)
    nugget <- fit$psill[1]
    sill   <- sum(fit$psill)
    range  <- fit$range[2]
    dep    <- round((1 - nugget / sill) * 100, 1)

    data.frame(Modelo = m$nome, model_code = m$model, kappa = ifelse(is.null(m$kappa), NA_real_, m$kappa),
               SQM = attr(fit, "SSErr"), Nugget = round(nugget, 4), Sill_Total = round(sill, 4),
               Alcance_km = round(range/1000, 1), Dependencia_pct = dep, Convergiu = TRUE)
  }, error = function(e) {
    data.frame(Modelo=m$nome, model_code=m$model, kappa=NA_real_, SQM=Inf, Nugget=NA, Sill_Total=NA, Alcance_km=NA, Dependencia_pct=NA, Convergiu=FALSE)
  })
})

resultados_fit <- resultados_fit %>% arrange(SQM) %>% mutate(Rank = row_number(), SQM_fmt = formatC(SQM, format="e", digits=2))
print(resultados_fit)

melhor <- resultados_fit %>% filter(Convergiu) %>% slice(1)
nome_melhor <- melhor$Modelo

vgm_final <- vgm(psill = melhor$Sill_Total - melhor$Nugget, model = melhor$model_code, range = melhor$Alcance_km * 1000, nugget = melhor$Nugget, kappa = melhor$kappa)
fit_melhor <- fit.variogram(vgm_emp, vgm_final, fit.method = 7)

write_csv(resultados_fit %>% select(-SQM_fmt), file.path(out_dir, "vgm_03_ranking_modelos.csv"))
saveRDS(fit_melhor, file.path(out_dir, "modelo_selecionado.rds"))

ALCANCE_PRATICO_M <- alcance_pratico_vgm(fit_melhor)
cat(sprintf("   Modelo vencedor: %s | parâmetro range: %.1f km | alcance prático: %.1f km\n",
            nome_melhor, fit_melhor$range[2]/1000, ALCANCE_PRATICO_M/1000))

dist_seq <- seq(0, max(vgm_emp$dist), length.out=250)
curvas_top <- variogramLine(fit_melhor, dist_vector = dist_seq)

p_vgm <- ggplot() +
  geom_point(data = vgm_emp, aes(x = dist/1000, y = gamma), size = 2.5, color = "black", alpha = 0.7) +
  geom_line(data = curvas_top, aes(x = dist/1000, y = gamma), color = "firebrick", linewidth = 1.2) +
  labs(title = paste("Fitted Semivariogram Model:", nome_melhor), x = "Distance (km)", y = "Semivariance (γ)") +
  theme_minimal()

ggsave(file.path(out_dir, "vgm_03_ajuste_modelos.png"), p_vgm, width = 10, height = 7, dpi = 600)

write_csv(as.data.frame(vgm_emp) %>% select(np, dist, gamma) %>% mutate(dist_km = dist/1000),
          file.path(out_dir, "vgm_01_variograma_empirico_pontos.csv"))
write_csv(curvas_top %>% mutate(dist_km = dist/1000),
          file.path(out_dir, "vgm_02_curva_ajustada_valores.csv"))

# ---- 5. Anisotropia ----
out_dir <- criar_saida(DIR_COMPLEMENTARES)
cat("5. Anisotropia: variogramas direcionais e busca do ângulo e da razão...\n")

direcoes   <- c(0, 45, 90, 135)
tolerancia <- 22.5

vgms_dir <- map(direcoes, function(ang) {
  variogram(FORMULA_KED, data = dados_sf, cutoff = 350000, width = 25000,
            alpha = ang, tol.hor = tolerancia) %>%
    mutate(direcao = paste0(ang, "°"))
})
vgm_dir_df <- bind_rows(vgms_dir)

dist_seq  <- seq(0, 350000, length.out = 300)
curva_iso <- variogramLine(fit_melhor, dist_vector = dist_seq) %>% mutate(direcao = "Isotrópico (ajustado)")

p_anis <- ggplot() +
  geom_point(data = vgm_dir_df, aes(x = dist/1000, y = gamma, color = direcao, shape = direcao), size = 2.2, alpha = 0.85) +
  geom_line(data = curva_iso, aes(x = dist/1000, y = gamma), color = "black", linetype = "dashed", linewidth = 0.8) +
  scale_color_brewer(palette = "Set1", name = "Direction") +
  scale_shape_manual(values = c(16, 17, 15, 18), name = "Direction") +
  labs(title = "Directional Semivariograms (Anisotropy)", x = "Distance (km)", y = "Semivariance (γ)") +
  theme_minimal(base_size = 12) + theme(legend.position = "bottom")

ggsave(file.path(out_dir, "anis_01_variogramas_direcionais.png"), p_anis, width = 10, height = 6, dpi = 600)

write_csv(as.data.frame(vgm_dir_df) %>% mutate(dist_km = dist/1000) %>% select(direcao, dist_km, np, gamma),
          file.path(out_dir, "anis_01b_variogramas_direcionais_pontos.csv"))
write_csv(curva_iso %>% mutate(dist_km = dist/1000), file.path(out_dir, "anis_01c_curva_isotropica_referencia.csv"))

sill_dir <- vgm_dir_df %>%
  filter(dist > 200000) %>%
  group_by(direcao) %>%
  summarise(gamma_medio_sill = round(mean(gamma), 4),
            alcance_aparente_km = round(min(dist[gamma > 0.9 * max(gamma)]) / 1000, 1),
            .groups = "drop")
write_csv(sill_dir, file.path(out_dir, "anis_02_sill_por_direcao.csv"))

cat("   Busca em grade para ângulo/razão de anisotropia (pode levar alguns minutos)...\n")

modelo_tendencia <- lm(FORMULA_KED, data = st_drop_geometry(dados_sf))
dados_sf$residuo_tendencia <- residuals(modelo_tendencia)

psill0  <- var(dados_sf$residuo_tendencia) * 0.8
nugget0 <- var(dados_sf$residuo_tendencia) * 0.2

# SSE do variograma exponencial após girar (ângulo) e comprimir (razão) as coordenadas
avaliar_anisotropia <- function(angulo, razao) {
  theta <- angulo * pi / 180
  coords_transf <- dados_sf %>%
    st_drop_geometry() %>%
    transmute(
      Xt = Xc * cos(theta) + Yc * sin(theta),
      Yt = (-Xc * sin(theta) + Yc * cos(theta)) / razao,
      residuo = residuo_tendencia
    )
  sf_t <- st_as_sf(coords_transf, coords = c("Xt", "Yt"), crs = NA)
  vgm_t <- tryCatch(variogram(residuo ~ 1, data = sf_t, cutoff = 350000, width = 20000),
                     error = function(e) NULL)
  if (is.null(vgm_t) || nrow(vgm_t) < 4) return(NA_real_)
  fit_t <- tryCatch(fit.variogram(vgm_t, vgm(psill = psill0, model = "Exp", range = 100000, nugget = nugget0)),
                     error = function(e) NULL)
  if (is.null(fit_t)) return(NA_real_)
  attr(fit_t, "SSErr")
}

grid_busca <- expand_grid(angulo = seq(0, 165, by = 15), razao = c(0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0))
grid_busca$SSE <- map2_dbl(grid_busca$angulo, grid_busca$razao, avaliar_anisotropia)

resultados_anis <- grid_busca %>% filter(!is.na(SSE)) %>% arrange(SSE)
write_csv(resultados_anis, file.path(out_dir, "anis_03_grid_busca_ellipse.csv"))

melhor_anis <- resultados_anis %>% slice(1)
cat(sprintf("   Anisotropia geométrica estimada: ângulo = %d°, razão = %.1f (SSE = %.3e)\n",
            melhor_anis$angulo, melhor_anis$razao, melhor_anis$SSE))
cat("   Razão = 1,0 equivale a isotropia; quanto menor a razão, mais forte a anisotropia.\n")

cat("03a concluído.\n")

# 04_temporal_e_uso_do_solo.R
# Análise temporal e de uso do solo: tendência de Sen e Mann-Kendall por pixel
# com FDR, mapas e comparação 2010 x 2025, krigagem do NDVI, série anual do
# MapBiomas por mesorregião e correlações entre tendência de Tmax e mudança
# de uso do solo.
#
# Requer : 03a_estrutura_espacial.R (centro das coordenadas)
#          dados_brutos/mapbiomas_tratado/mapbiomas_mg_2010.tif a _2024.tif
# Saídas : resultados/02_tendencia_10_25, 03_mapeamento_ndvi_macrorregiao,
#          04b_mapbiomas_serie_anual e 05_analises_complementares

if (!exists("DIR_CODIGO")) DIR_CODIGO <- getwd()
source(file.path(DIR_CODIGO, "00_config.R"))

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
  library(gstat)
  library(geobr)
  library(patchwork)
  library(viridis)
})

out_dir <- criar_saida(DIR_TENDENCIA)

# ---- 1. Painel anual 2010-2025 ----
cat("1. Carregando painel anual completo...\n")
painel <- readRDS(ARQ_BASE_ANUAL)
anos <- sort(unique(painel$ano))
cat("   Anos disponíveis no painel:", paste(anos, collapse=", "), "\n")

tmax_wide <- painel %>%
  select(lon, lat, ano, tmax_media) %>%
  pivot_wider(names_from = ano, values_from = tmax_media, names_prefix = "ano_")

ndvi_wide <- painel %>%
  select(lon, lat, ano, ndvi_media_ano) %>%
  pivot_wider(names_from = ano, values_from = ndvi_media_ano, names_prefix = "ano_")

stopifnot(nrow(tmax_wide) == nrow(ndvi_wide))
stopifnot(all(tmax_wide$lon == ndvi_wide$lon), all(tmax_wide$lat == ndvi_wide$lat))

coords    <- tmax_wide %>% select(lon, lat)
mat_tmax  <- as.matrix(tmax_wide %>% select(starts_with("ano_")))
mat_ndvi  <- as.matrix(ndvi_wide %>% select(starts_with("ano_")))

# ---- 2. Tendência por pixel: Sen, Mann-Kendall e FDR ----
cat("2. Calculando tendências (Sen's slope + Mann-Kendall) por pixel...\n")

tendencia_mk <- function(mat, anos) mk_sen_matriz(mat, anos)[, c("sen_slope", "mk_Z", "mk_p")]

tend_tmax <- tendencia_mk(mat_tmax, anos)
tend_ndvi <- tendencia_mk(mat_ndvi, anos)

resultado_tend <- bind_cols(
  coords,
  sen_slope_tmax = tend_tmax$sen_slope,
  mk_p_tmax      = tend_tmax$mk_p,
  sig_tmax       = tend_tmax$mk_p < 0.05,
  sen_slope_ndvi = tend_ndvi$sen_slope,
  mk_p_ndvi      = tend_ndvi$mk_p,
  sig_ndvi       = tend_ndvi$mk_p < 0.05
) %>%
  mutate(tendencia_total_16anos = sen_slope_tmax * (max(anos) - min(anos)))

fdr_tmax <- fdr_bh(resultado_tend$mk_p_tmax, q = 0.05)
fdr_ndvi <- fdr_bh(resultado_tend$mk_p_ndvi, q = 0.05)
resultado_tend <- resultado_tend %>%
  mutate(q_bh_tmax = fdr_tmax$q, sig_tmax_fdr = fdr_tmax$rejeita,
         q_bh_ndvi = fdr_ndvi$q, sig_ndvi_fdr = fdr_ndvi$rejeita)

write_csv(resultado_tend, file.path(out_dir, "tendencia_01_sen_mk_por_pixel.csv"))

pct_sig <- mean(resultado_tend$sig_tmax, na.rm = TRUE) * 100
pct_sig_ndvi <- mean(resultado_tend$sig_ndvi, na.rm = TRUE) * 100
cat(sprintf("   Área com tendência de Tmax significativa (Mann-Kendall, p<0,05): %.1f%%\n", pct_sig))
cat(sprintf("   Mediana da inclinação de Sen (Tmax): %.4f °C/ano (%.3f °C acumulados em %d anos)\n",
            median(resultado_tend$sen_slope_tmax, na.rm=TRUE),
            median(resultado_tend$tendencia_total_16anos, na.rm=TRUE),
            max(anos) - min(anos)))

resumo_tendencia <- data.frame(
  Metrica = c("N_pixels", "Pct_area_Tmax_significativa_p05", "Pct_area_NDVI_significativa_p05",
              "Mediana_sen_slope_Tmax_C_por_ano", "Mediana_delta_acumulado_Tmax_16anos",
              "Minimo_sen_slope_Tmax", "Maximo_sen_slope_Tmax",
              "Mediana_sen_slope_NDVI_por_ano"),
  Valor = c(nrow(resultado_tend), round(pct_sig, 2), round(pct_sig_ndvi, 2),
            round(median(resultado_tend$sen_slope_tmax, na.rm=TRUE), 4),
            round(median(resultado_tend$tendencia_total_16anos, na.rm=TRUE), 4),
            round(min(resultado_tend$sen_slope_tmax, na.rm=TRUE), 4),
            round(max(resultado_tend$sen_slope_tmax, na.rm=TRUE), 4),
            round(median(resultado_tend$sen_slope_ndvi, na.rm=TRUE), 6))
)
write_csv(resumo_tendencia, file.path(out_dir, "tendencia_00_resumo_geral.csv"))

pct_sig_fdr      <- mean(resultado_tend$sig_tmax_fdr, na.rm = TRUE) * 100
pct_sig_ndvi_fdr <- mean(resultado_tend$sig_ndvi_fdr, na.rm = TRUE) * 100
resumo_fdr <- data.frame(
  Variavel = c("Tmax", "NDVI"),
  N_testes = c(fdr_tmax$m, fdr_ndvi$m),
  Pct_area_sig_p_bruto_05 = round(c(pct_sig, pct_sig_ndvi), 2),
  Pct_area_sig_FDR_BH_q05 = round(c(pct_sig_fdr, pct_sig_ndvi_fdr), 2)
)
write_csv(resumo_fdr, file.path(out_dir, "tendencia_00b_resumo_fdr.csv"))
cat("   Área significativa — bruto x FDR (BH, q = 0,05):\n"); print(resumo_fdr)

# ---- 3. Mapas de tendência ----
cat("3. Gerando mapas de tendência...\n")
mg_border <- obter_mg_uf(4326)

p_tend <- ggplot(resultado_tend) +
  geom_tile(aes(lon, lat, fill = tendencia_total_16anos)) +
  scale_fill_gradient2(low="blue", mid="white", high="red", midpoint=0,
                        name="Cumulative\nΔTmax\n2010-2025 (°C)") +
  geom_sf(data = mg_border, fill = NA, color = "black", inherit.aes = FALSE) +
  geom_point(data = filter(resultado_tend, sig_tmax), aes(lon, lat),
             size = 0.15, alpha = 0.25, color = "black") +
  labs(title = "Mean Maximum Temperature Trend (2010-2025) — Sen's Slope",
       subtitle = "Stippling: pixels with significant trend (Mann-Kendall, p < 0.05)",
       x = "Longitude", y = "Latitude") +
  theme_minimal()

ggsave(file.path(out_dir, "tendencia_02_mapa_sen_slope.png"), p_tend, width=10, height=8, dpi=300)

p_ndvi_tend <- ggplot(resultado_tend) +
  geom_tile(aes(lon, lat, fill = sen_slope_ndvi * (max(anos)-min(anos)))) +
  scale_fill_gradient2(low="#8c510a", mid="white", high="#01665e", midpoint=0,
                        name="Cumulative\nΔNDVI\n2010-2025") +
  geom_sf(data = mg_border, fill = NA, color = "black", inherit.aes = FALSE) +
  labs(title = "NDVI Trend (2010-2025) — Sen's Slope", x = "Longitude", y = "Latitude") +
  theme_minimal()

ggsave(file.path(out_dir, "tendencia_03_mapa_sen_slope_ndvi.png"), p_ndvi_tend, width=10, height=8, dpi=300)

# ---- 4. Tendência de NDVI x tendência de Tmax ----
cat("4. Correlação entre tendências (NDVI x Tmax)...\n")

rho_tendencias <- cor(resultado_tend$sen_slope_ndvi, resultado_tend$sen_slope_tmax,
                       method = "spearman", use = "complete.obs")
cat(sprintf("   Spearman entre tendência de NDVI e tendência de Tmax (pixel a pixel): rho = %.3f\n", rho_tendencias))

set.seed(SEED_GLOBAL)
amostra <- resultado_tend %>%
  filter(!is.na(sen_slope_ndvi), !is.na(sen_slope_tmax)) %>%
  slice_sample(n = min(5000, nrow(.)))

p_scatter_tend <- ggplot(amostra, aes(x = sen_slope_ndvi, y = sen_slope_tmax)) +
  geom_point(alpha=0.25, size=0.7, color="steelblue") +
  geom_smooth(method="lm", se=TRUE, color="firebrick") +
  geom_hline(yintercept=0, linetype="dotted") + geom_vline(xintercept=0, linetype="dotted") +
  annotate("text", x=Inf, y=Inf, hjust=1.1, vjust=1.5,
           label=paste0("rho = ", round(rho_tendencias,3), " (Spearman)")) +
  labs(title = "Relationship between NDVI and Tmax Trends",
       x="Sen's Slope — NDVI (units/year)", y="Sen's Slope — Tmax (°C/year)") +
  theme_minimal()
ggsave(file.path(out_dir, "tendencia_04_scatter_sen_ndvi_tmax.png"), p_scatter_tend, width=7, height=6, dpi=300)

write_csv(data.frame(rho_spearman_tendencias = round(rho_tendencias,4),
                      n_pixels = sum(!is.na(amostra$sen_slope_ndvi))),
          file.path(out_dir, "tendencia_05_correlacao_tendencias.csv"))

# ---- 5. Comparação 2010 x 2025 (referência) ----
cat("5. KED anual de 2010 e 2025 (comparação de referência)...\n")

centro <- readRDS(caminho_resultado(DIR_KED, "centro_coordenadas.rds"))
FORMULA_KED_ANO <- tmax_media ~ Xc + Yc + I(Xc^2) + I(Yc^2) + I(Xc*Yc) + altitude + ndvi_media_ano

grid_wgs <- st_make_grid(mg_border, cellsize=0.05, what="centers") %>% st_as_sf() %>% st_filter(mg_border)

# Ajusta os modelos candidatos e devolve o de menor SQM
ajustar_melhor_variograma <- function(vgm_emp) {
  sill0 <- max(vgm_emp$gamma); nugget0 <- min(vgm_emp$gamma); psill0 <- sill0 - nugget0
  res <- map(MODELOS_VARIOGRAMA, function(m) {
    tryCatch({
      vgm_init <- if (!is.null(m$kappa)) vgm(psill=psill0, model=m$model, range=150000, nugget=nugget0, kappa=m$kappa)
                  else vgm(psill=psill0, model=m$model, range=150000, nugget=nugget0)
      fit <- fit.variogram(vgm_emp, vgm_init, fit.method = 7)
      sqm <- attr(fit, "SSErr")
      if (is.null(sqm)) sqm <- NA_real_
      list(nome=m$nome, SQM=sqm, fit_obj=fit)
    }, error = function(e) NULL)
  })
  res <- compact(res)
  if (length(res) == 0) stop("Nenhum modelo de variograma convergiu para este ano.")
  sqms <- map_dbl(res, "SQM")
  res[[which.min(sqms)]]$fit_obj
}

# KED de um ano na grade de 0,05°, com a mesma vizinhança do KED do período
processar_ano <- function(ano_ref) {
  cat("   Processando ano:", ano_ref, "\n")
  dados_sf <- painel %>% filter(ano == ano_ref) %>% projetar_pontos(centro)

  vgm_emp <- variogram(FORMULA_KED_ANO, data = dados_sf, cutoff = 350000)
  fit_vgm <- ajustar_melhor_variograma(vgm_emp)
  maxdist_ano <- alcance_pratico_vgm(fit_vgm)
  cat("   Alcance prático ajustado para", ano_ref, ":", round(maxdist_ano/1000,1), "km\n")

  idx <- st_nearest_feature(grid_wgs, st_transform(dados_sf, 4326))
  grid_pred <- grid_wgs %>% st_transform(5880) %>%
    mutate(X = st_coordinates(.)[,1], Y = st_coordinates(.)[,2],
           Xc = X - centro["X_centro"], Yc = Y - centro["Y_centro"],
           altitude = dados_sf$altitude[idx], ndvi_media_ano = dados_sf$ndvi_media_ano[idx])

  krig_res <- krige(FORMULA_KED_ANO, locations = dados_sf, newdata = grid_pred, model = fit_vgm,
                     nmax = NMAX, omax = OMAX, nmin = NMIN, maxdist = maxdist_ano)
  n_na <- sum(is.na(krig_res$var1.pred))
  if (n_na > 0) cat("   ATENÇÃO:", n_na, "pixels sem predição em", ano_ref, "(nmin não atingido).\n")
  n_implausivel <- sum(abs(krig_res$var1.pred) > 60 | krig_res$var1.pred < 0, na.rm = TRUE)
  if (n_implausivel > 0) {
    cat("   ATENÇÃO:", n_implausivel, "pixels com predição implausível em", ano_ref, "— definindo como NA.\n")
    krig_res$var1.pred[abs(krig_res$var1.pred) > 60 | krig_res$var1.pred < 0] <- NA
  }
  krig_res %>% st_transform(4326) %>%
    mutate(lon=st_coordinates(.)[,1], lat=st_coordinates(.)[,2], tmax=var1.pred, var=var1.var,
           ndvi = grid_pred$ndvi_media_ano, ano = ano_ref) %>%
    st_drop_geometry()
}

lista_resultados <- map(c(2010, 2025), processar_ano)
names(lista_resultados) <- c("ano_2010","ano_2025")

df_comparativo <- lista_resultados$ano_2010 %>%
  select(lon, lat, tmax_2010=tmax, var_2010=var, ndvi_2010=ndvi) %>%
  inner_join(lista_resultados$ano_2025, by=c("lon","lat")) %>%
  rename(tmax_2025=tmax, var_2025=var, ndvi_2025=ndvi) %>%
  mutate(delta_tmax = tmax_2025 - tmax_2010,
         delta_ndvi = ndvi_2025 - ndvi_2010,
         significancia = abs(delta_tmax) / sqrt(var_2010 + var_2025))

m1 <- ggplot(df_comparativo) + geom_tile(aes(lon, lat, fill=tmax_2010)) +
  scale_fill_viridis_c(option="inferno", name="Tmax (°C)") + geom_sf(data=mg_border, fill=NA, color="black") + theme_minimal() + labs(title="Tmax 2010", x="Longitude", y="Latitude")
m2 <- ggplot(df_comparativo) + geom_tile(aes(lon, lat, fill=tmax_2025)) +
  scale_fill_viridis_c(option="inferno", name="Tmax (°C)") + geom_sf(data=mg_border, fill=NA, color="black") + theme_minimal() + labs(title="Tmax 2025", x="Longitude", y="Latitude")
m3 <- ggplot(df_comparativo) + geom_tile(aes(lon, lat, fill=delta_tmax)) +
  scale_fill_gradient2(low="blue", mid="white", high="red", midpoint=0, name="ΔTmax (°C)") +
  geom_sf(data=mg_border, fill=NA, color="black") + theme_minimal() + labs(title="ΔTmax (2025 - 2010 Reference Comparison)", x="Longitude", y="Latitude")
m4 <- ggplot(df_comparativo) + geom_tile(aes(lon, lat, fill=significancia)) +
  scale_fill_viridis_c(option="mako", name="|Z-score|") + geom_sf(data=mg_border, fill=NA, color="black") + theme_minimal() + labs(title="Statistical Significance (|Z-score|)", x="Longitude", y="Latitude")

ggsave(file.path(out_dir, "PAINEL_COMPLETO_REFERENCIA.png"), (m1 + m2) / (m3 + m4), width=16, height=14, dpi=300)

biomas <- tryCatch({
  read_biomes(year=2019, showProgress = FALSE) %>% st_transform(4326)
}, error = function(e) NULL)

macros <- tryCatch({
  read_region(year=2020, showProgress = FALSE) %>% st_transform(4326)
}, error = function(e) NULL)

df_sf <- st_as_sf(df_comparativo, coords=c("lon","lat"), crs=4326)
if (!is.null(biomas)) {
  df_sf <- st_join(df_sf, biomas) %>% rename(bioma = name_biome)
} else {
  df_sf$bioma <- NA_character_
}
if (!is.null(macros)) {
  df_sf <- st_join(df_sf, macros) %>% rename(regiao = name_region)
} else {
  df_sf$regiao <- "Sudeste"
}
df_final_transm <- df_sf %>% st_drop_geometry()

write.csv2(df_final_transm, file.path(out_dir, "BASE_CONSOLIDADA_MG_2010_2025_REFERENCIA.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# ---- 6. Krigagem ordinária do NDVI médio ----
cat("6. Krigagem ordinária do NDVI e médias por região intermediária...\n")
out_dir <- criar_saida("03_mapeamento_ndvi_macrorregiao")
dados_sf <- projetar_pontos(readRDS(ARQ_BASE_PERIODO))

macros <- read_intermediate_region(year = 2020, showProgress = FALSE) %>%
  filter(abbrev_state == "MG") %>% st_transform(5880)

dados_sf <- st_join(dados_sf, st_transform(macros, 5880))

vgm_ndvi <- variogram(ndvi_media_decada ~ 1, data = dados_sf, cutoff = 300000)
fit_ndvi <- fit.variogram(vgm_ndvi, vgm(psill = var(dados_sf$ndvi_media_decada), "Sph", 200000, nugget = 0.01))

write_csv(as.data.frame(vgm_ndvi) %>% select(np, dist, gamma) %>% mutate(dist_km = dist/1000),
          file.path(out_dir, "ndvi_00_variograma_empirico_pontos.csv"))
write_csv(as.data.frame(fit_ndvi), file.path(out_dir, "ndvi_00b_variograma_parametros_ajustados.csv"))

mg_border <- obter_mg_uf(5880)
grid <- st_make_grid(mg_border, cellsize = 20000, what = "centers") %>% st_as_sf() %>% st_filter(mg_border) %>%
  mutate(X = st_coordinates(.)[,1], Y = st_coordinates(.)[,2])

krig_ndvi <- krige(ndvi_media_decada ~ 1, locations = dados_sf, newdata = grid, model = fit_ndvi, nmax = 30)

grid_ndvi_plot <- krig_ndvi %>%
  st_transform(4326) %>%
  mutate(lon = st_coordinates(.)[,1], lat = st_coordinates(.)[,2],
         ndvi_pred = var1.pred, ndvi_var = var1.var) %>%
  st_drop_geometry()
write_csv(grid_ndvi_plot, file.path(out_dir, "ndvi_01_krigagem_grid_resultado.csv"))

p_ndvi_krig <- ggplot(grid_ndvi_plot, aes(x = lon, y = lat, fill = ndvi_pred)) +
  geom_tile() +
  scale_fill_viridis_c(option = "viridis", name = "NDVI") +
  geom_sf(data = st_transform(mg_border, 4326), fill = NA, color = "black", linewidth = 0.4, inherit.aes = FALSE) +
  labs(title = "Ordinary Kriging of Mean NDVI (2010-2025) — Minas Gerais", x = "Longitude", y = "Latitude") +
  theme_minimal()
ggsave(file.path(out_dir, "ndvi_02_mapa_krigagem.png"), p_ndvi_krig, width = 10, height = 8, dpi = 300)

tabela_macro <- dados_sf %>% st_drop_geometry() %>% group_by(name_intermediate) %>%
  summarise(N_pontos = n(), NDVI_medio = mean(ndvi_media_decada, na.rm = TRUE)) %>% arrange(desc(NDVI_medio))
write_csv(tabela_macro, file.path(out_dir, "TABELA_NDVI_MACRORREGIAO.csv"))

# ---- 7. Série anual do MapBiomas por mesorregião ----
cat("7. Série anual do MapBiomas (2010-2024) por mesorregião...\n")
out_dir <- criar_saida("04b_mapbiomas_serie_anual")
dados_base <- readRDS(ARQ_BASE_PERIODO)

mesos <- tryCatch({
  read_meso_region(year = 2020, showProgress = FALSE) %>%
    filter(abbrev_state == "MG") %>%
    st_transform(4326)
}, error = function(e) NULL)
if (is.null(mesos)) {
  mesos <- st_read(SHP_MESO, quiet = TRUE) %>%
    st_transform(4326) %>%
    rename(name_meso = nm_meso)
}
dados_sf <- st_as_sf(dados_base, coords = c("lon", "lat"), crs = 4326)
dados_sf <- st_join(dados_sf, mesos)

anos_disponiveis <- 2010:2024   # 2024 é usado como aproximação de 2025
cat("   Extraindo classes do MapBiomas para", length(anos_disponiveis), "anos:",
    paste(range(anos_disponiveis), collapse = "-"), "\n")

# Classe do MapBiomas em cada pixel para um ano
extrair_ano <- function(ano) {
  cat("   Ano", ano, "...\n")
  r <- terra::rast(arquivo_mapbiomas(ano))
  pontos <- dados_sf %>% st_transform(terra::crs(r))
  id_classe <- terra::extract(r, terra::vect(pontos))[, 2]
  tibble(
    ponto_id = seq_len(nrow(dados_sf)),
    name_meso = dados_sf$name_meso,
    ano = ano,
    id = id_classe
  )
}

serie_longa <- map_dfr(anos_disponiveis, extrair_ano)

serie_longa <- serie_longa %>%
  left_join(LEGENDA_MAPBIOMAS, by = "id") %>%
  mutate(classe_nome = replace_na(classe_nome, "Outros/Não classificado"))

cat("   Tabulando percentuais por mesorregião, ano e classe...\n")

todas_mesos <- unique(na.omit(serie_longa$name_meso))
todas_classes <- unique(c(LEGENDA_MAPBIOMAS$classe_nome, "Outros/Não classificado"))
template <- expand_grid(Mesorregiao = todas_mesos, Ano = anos_disponiveis, Classe = todas_classes)

contagem <- serie_longa %>%
  filter(!is.na(name_meso)) %>%
  count(name_meso, ano, classe_nome, name = "n")

tabela_serie <- template %>%
  left_join(contagem, by = c("Mesorregiao" = "name_meso", "Ano" = "ano", "Classe" = "classe_nome")) %>%
  mutate(n = replace_na(n, 0)) %>%
  group_by(Mesorregiao, Ano) %>%
  mutate(`Percentual (%)` = (n / sum(n)) * 100) %>%
  ungroup() %>%
  select(Mesorregiao, Ano, Classe, `Percentual (%)`) %>%
  arrange(Mesorregiao, Classe, Ano)

write_csv(tabela_serie, file.path(out_dir, "MAPBIOMAS_SERIE_ANUAL_MESO_CLASSE_2010_2024.csv"))
cat("   Salvo: MAPBIOMAS_SERIE_ANUAL_MESO_CLASSE_2010_2024.csv (",
    nrow(tabela_serie), "linhas: ", length(todas_mesos), "mesorregiões x",
    length(anos_disponiveis), "anos x", length(todas_classes), "classes)\n")

cat("   Calculando tendência linear 2010-2024 por mesorregião e classe...\n")

tendencia_classe <- tabela_serie %>%
  group_by(Mesorregiao, Classe) %>%
  summarise(
    pct_2010 = `Percentual (%)`[Ano == min(Ano)],
    pct_2024 = `Percentual (%)`[Ano == max(Ano)],
    delta_pontos_percentuais = pct_2024 - pct_2010,
    inclinacao_linear_pp_por_ano = coef(lm(`Percentual (%)` ~ Ano))[2],
    .groups = "drop"
  ) %>%
  arrange(Mesorregiao, desc(abs(delta_pontos_percentuais)))

write_csv(tendencia_classe, file.path(out_dir, "MAPBIOMAS_TENDENCIA_2010_2024_MESO_CLASSE.csv"))
cat("   Salvo: MAPBIOMAS_TENDENCIA_2010_2024_MESO_CLASSE.csv\n")

cat("   Gerando figura exploratória da série anual...\n")

classes_chave <- c("Formação Florestal", "Formação Savânica", "Pastagem",
                    "Mosaico de Usos", "Café", "Soja", "Silvicultura",
                    "Área Urbanizada")

p_serie <- tabela_serie %>%
  filter(Classe %in% classes_chave) %>%
  mutate(Classe = recode(Classe,
                         "Formação Florestal" = "Forest Formation",
                         "Formação Savânica" = "Savanna Formation",
                         "Pastagem" = "Pasture",
                         "Mosaico de Usos" = "Mosaic of Uses",
                         "Café" = "Coffee",
                         "Soja" = "Soybean",
                         "Silvicultura" = "Planted Forest",
                         "Área Urbanizada" = "Urban Area")) %>%
  ggplot(aes(x = Ano, y = `Percentual (%)`, color = Classe)) +
  geom_line(linewidth = 0.6) +
  facet_wrap(~Mesorregiao, scales = "free_y") +
  labs(title = "Annual Land Use and Land Cover Trajectory by Mesoregion (2010–2024)",
       x = "Year", y = "Area Coverage (%)", color = "Land Cover Class") +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom")

ggsave(file.path(out_dir, "mapbiomas_serie_01_trajetoria_classes_chave.png"),
       p_serie, width = 14, height = 10, dpi = 300)

# ---- 8. Tendência de Tmax x mudança de uso do solo por mesorregião ----
cat("8. Correlações entre tendência de Tmax e mudança de uso do solo...\n")
out_dir <- criar_saida(DIR_COMPLEMENTARES)
dados_decada <- readRDS(ARQ_BASE_PERIODO)
tend_pixel <- read_csv(caminho_resultado(DIR_TENDENCIA, "tendencia_01_sen_mk_por_pixel.csv"), show_col_types = FALSE)
mesos <- st_read(SHP_MESO, quiet = TRUE) %>% st_transform(4326)

tend_sf <- st_as_sf(tend_pixel, coords = c("lon", "lat"), crs = 4326)
tend_meso <- st_join(tend_sf, mesos %>% select(nm_meso)) %>% st_drop_geometry() %>% filter(!is.na(nm_meso))

N_ANOS_INTERVALO <- 2025 - 2010  # temperatura e NDVI: 2010-2025; uso do solo: 2010-2024

resumo_meso <- tend_meso %>%
  mutate(tendencia_total_ndvi = sen_slope_ndvi * N_ANOS_INTERVALO) %>%
  group_by(nm_meso) %>%
  summarise(delta_tmax_medio = round(mean(tendencia_total_16anos, na.rm = TRUE), 4),
            delta_ndvi_medio = round(mean(tendencia_total_ndvi, na.rm = TRUE), 4),
            n_pixels = n(), .groups = "drop") %>%
  rename(name_meso = nm_meso)

r2010 <- terra::rast(arquivo_mapbiomas(2010))
r2024 <- terra::rast(arquivo_mapbiomas(2024))

mesos_rename <- mesos %>% rename(name_meso = nm_meso)
dados_base_sf <- st_as_sf(dados_decada, coords = c("lon", "lat"), crs = 4326)
dados_base_sf <- st_join(dados_base_sf, mesos_rename %>% select(name_meso))

pontos_proj2010 <- dados_base_sf %>% st_transform(terra::crs(r2010))
pontos_proj2024 <- dados_base_sf %>% st_transform(terra::crs(r2024))
dados_base_sf$class_2010 <- terra::extract(r2010, terra::vect(pontos_proj2010))[, 2]
dados_base_sf$class_2024 <- terra::extract(r2024, terra::vect(pontos_proj2024))[, 2]

delta_uso_meso <- purrr::imap_dfr(CATEGORIAS_USO, function(ids, nome) {
  dados_base_sf %>%
    st_drop_geometry() %>%
    filter(!is.na(name_meso)) %>%
    group_by(name_meso) %>%
    summarise(prop_2010 = 100 * mean(class_2010 %in% ids),
              prop_2024 = 100 * mean(class_2024 %in% ids), .groups = "drop") %>%
    mutate(classe = nome, delta_uso = prop_2024 - prop_2010)
})

cor_df <- delta_uso_meso %>% left_join(resumo_meso, by = "name_meso") %>% filter(!is.na(delta_tmax_medio))
write_csv(cor_df, file.path(out_dir, "correl_01_delta_tendencia_tmax_delta_uso_meso.csv"))

cor_spearman <- cor_df %>%
  group_by(classe) %>%
  summarise(n_mesorregioes = n(),
            rho_tendencia_tmax = round(cor(delta_uso, delta_tmax_medio, method = "spearman", use = "complete.obs"), 3),
            .groups = "drop") %>%
  arrange(desc(abs(rho_tendencia_tmax)))
write_csv(cor_spearman, file.path(out_dir, "correl_02_spearman_por_classe.csv"))
cat("   Correlação Δuso x tendência de Tmax (16 anos) por classe:\n")
print(cor_spearman)

cat("   Correlação parcial (Spearman, controlando altitude)...\n")

base_partial <- tend_pixel %>%
  inner_join(dados_decada %>% select(lon, lat, altitude), by = c("lon", "lat")) %>%
  filter(!is.na(sen_slope_ndvi), !is.na(sen_slope_tmax), !is.na(altitude))

rho_bruto   <- cor(base_partial$sen_slope_ndvi, base_partial$sen_slope_tmax, method = "spearman")
rho_parcial <- spearman_parcial(base_partial$sen_slope_ndvi, base_partial$sen_slope_tmax, base_partial$altitude)

correl_parcial_df <- data.frame(
  Correlacao = c("Spearman bruta (tendência NDVI x tendência Tmax)",
                 "Spearman parcial, controlando altitude"),
  rho = round(c(rho_bruto, rho_parcial), 4),
  n_pixels = nrow(base_partial)
)
write_csv(correl_parcial_df, file.path(out_dir, "correl_03_parcial_controlando_altitude.csv"))
cat("   Bruta:", round(rho_bruto,3), " | Parcial (controlando altitude):", round(rho_parcial,3), "\n")

cat("04 concluído.\n")

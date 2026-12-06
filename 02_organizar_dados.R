# 02_organizar_dados.R
# Monta as duas bases tabulares da análise a partir dos dados brutos:
#   base do período: um registro por pixel, médias de 2010-2025
#   base anual     : um registro por pixel e ano
# Cada pixel recebe a altitude do ponto SRTM mais próximo e o NDVI do
# polígono da grade de 5 km que o contém.
#
# Entradas (dados_brutos/, ver dados_brutos/LEIAME.md)
#   chirts_pixels_tmax_tmin_mg.csv  lon, lat, ano, mes, tmax, tmin (01_baixar_dados.py)
#   altitude_mg_grid_chirts.csv     lon, lat, elevation
#   grid_5km/grid_chirts_5km.shp    polígonos da grade (id_row)
#   ndvi_total_mg.rds               id_row, ano, mean
# Saídas
#   dados_tratados/base_temp_periodo_com_altNDVI.rds
#   dados_tratados/base_temp_2010-2025_anual_com_altNDVI.rds

if (!exists("DIR_CODIGO")) DIR_CODIGO <- getwd()
source(file.path(DIR_CODIGO, "00_config.R"))

suppressPackageStartupMessages({
  library(tidyverse)
  library(sf)
})

ANOS <- 2010:2025

pontos_wgs84 <- function(df) st_as_sf(df, coords = c("lon", "lat"), crs = 4326, remove = FALSE)

# Média e percentil 95 das temperaturas mensais, agrupando pelas colunas em `...`
resumir_temperatura <- function(df, ...) {
  df %>%
    group_by(...) %>%
    summarise(
      tmax_media = mean(tmax, na.rm = TRUE),
      tmin_media = mean(tmin, na.rm = TRUE),
      tmax_p95   = quantile(tmax, probs = 0.95, na.rm = TRUE, names = FALSE),
      tmin_p95   = quantile(tmin, probs = 0.95, na.rm = TRUE, names = FALSE),
      .groups = "drop"
    ) %>%
    filter(!is.na(tmax_p95), !is.na(tmin_p95))
}

# ---- 1. Temperatura (CHIRTS-ERA5 mensal) ----
cat("1. Temperatura mensal CHIRTS-ERA5...\n")
chirts <- read_csv("dados_brutos/chirts_pixels_tmax_tmin_mg.csv", show_col_types = FALSE) %>%
  filter(ano %in% ANOS)

meses_por_pixel <- count(chirts, lon, lat)
cat("   Pixels:", nrow(meses_por_pixel), "| meses por pixel:",
    paste(range(meses_por_pixel$n), collapse = " a "), "(esperado:", 12 * length(ANOS), ")\n")

temp_periodo <- resumir_temperatura(chirts, lon, lat)
temp_anual   <- resumir_temperatura(chirts, lon, lat, ano)

# ---- 2. Altitude (SRTM, ponto mais próximo) ----
cat("2. Altitude...\n")
altitude <- read_csv("dados_brutos/altitude_mg_grid_chirts.csv", show_col_types = FALSE) %>%
  rename(altitude = elevation) %>%
  filter(!is.na(lon), !is.na(lat), !is.na(altitude))

pixels <- distinct(temp_periodo, lon, lat)
pixels_sf <- pontos_wgs84(pixels)
pixels$altitude <- altitude$altitude[st_nearest_feature(pixels_sf, pontos_wgs84(altitude))]

# ---- 3. NDVI (MODIS, por polígono da grade de 5 km) ----
cat("3. NDVI...\n")
grade <- st_read("dados_brutos/grid_5km/grid_chirts_5km.shp", quiet = TRUE) %>% st_transform(4326)
idx_poligono <- st_nearest_feature(pixels_sf, grade)
# Sem a coluna id_row, vale a ordem dos polígonos, que é a numeração usada na exportação do NDVI
pixels$id_row <- if ("id_row" %in% names(grade)) grade$id_row[idx_poligono] else idx_poligono

ndvi <- readRDS("dados_brutos/ndvi_total_mg.rds")
ndvi_anual <- ndvi %>%
  group_by(id_row, ano) %>%
  summarise(ndvi_media_ano = mean(mean, na.rm = TRUE), .groups = "drop")
ndvi_periodo <- ndvi %>%
  filter(ano %in% ANOS) %>%
  group_by(id_row) %>%
  summarise(ndvi_media_decada = mean(mean, na.rm = TRUE), .groups = "drop")

# ---- 4. Bases finais ----
cat("4. Montando as bases...\n")
base_periodo <- temp_periodo %>%
  inner_join(pixels, by = c("lon", "lat")) %>%
  left_join(ndvi_periodo, by = "id_row") %>%
  filter(!is.na(ndvi_media_decada), !is.na(altitude)) %>%
  select(lon, lat, tmax_media, tmin_media, tmax_p95, tmin_p95, ndvi_media_decada, altitude)

base_anual <- temp_anual %>%
  inner_join(pixels, by = c("lon", "lat")) %>%
  semi_join(base_periodo, by = c("lon", "lat")) %>%
  left_join(ndvi_anual, by = c("id_row", "ano")) %>%
  filter(!is.na(ndvi_media_ano)) %>%
  select(lon, lat, ano, tmax_media, tmin_media, tmax_p95, tmin_p95, altitude, ndvi_media_ano) %>%
  arrange(lon, lat, ano)

# A tendência por pixel usa o painel completo (um valor por ano)
anos_por_pixel <- count(base_anual, lon, lat)$n
if (any(anos_por_pixel != length(ANOS))) {
  warning(sum(anos_por_pixel != length(ANOS)), " pixels sem os ", length(ANOS), " anos completos na base anual")
}

cat("   Base do período:", nrow(base_periodo), "pixels\n")
cat("   Base anual     :", nrow(base_anual), "registros\n")

dir.create("dados_tratados", showWarnings = FALSE)
saveRDS(base_periodo, ARQ_BASE_PERIODO)
saveRDS(base_anual, ARQ_BASE_ANUAL)
cat("02 concluído.\n")

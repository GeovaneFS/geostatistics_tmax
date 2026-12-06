# Dados brutos

Nenhum arquivo desta pasta é versionado. As bases já processadas estão em
`dados_tratados/` e bastam para rodar a análise (scripts 03a em diante).
Os arquivos abaixo só são necessários para refazer as bases com `02_organizar_dados.R`.

| Arquivo | Conteúdo | Origem |
|---|---|---|
| `chirts_pixels_tmax_tmin_mg.csv` | Tmax e Tmin mensais por pixel (lon, lat, ano, mes, tmax, tmin), 2010-2025 | `01_baixar_dados.py` (CHIRTS-ERA5, https://doi.org/10.15780/G2F08J) |
| `altitude_mg_grid_chirts.csv` | Altitude SRTM nos pontos da grade (lon, lat, elevation) | exportação do Google Earth Engine |
| `grid_5km/grid_chirts_5km.shp` | Polígonos da grade de 5 km com a coluna `id_row` | grade usada na exportação do NDVI |
| `ndvi_total_mg.rds` | NDVI MODIS médio por polígono e ano (id_row, ano, mean) | exportação do Google Earth Engine |
| `mapbiomas_tratado/mapbiomas_mg_AAAA.tif` | Uso e cobertura da terra, 2010 a 2024 | MapBiomas Coleção 10 (https://brasil.mapbiomas.org), recorte de Minas Gerais |

Os rasters do MapBiomas são necessários para o script 04. O uso do solo de
2024 é usado como aproximação para 2025.

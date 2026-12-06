# Variação espaço-temporal da temperatura máxima média em Minas Gerais, 2010-2025

Código R e dados processados do artigo *Spatial-temporal variation of mean maximum temperature associated with NDVI, elevation, and land use in a southeastern Brazilian state from 2010 to 2025*.

Autores: Geovane Fernandes da Silva, Gean Pereira Damaceno, Luiz Otávio Pala e João Domingos Scalon (Universidade Federal de Lavras, UFLA).

## Dados

| Variável | Fonte | Período |
|---|---|---|
| Temperatura máxima mensal, 0,05° | CHIRTS-ERA5, Climate Hazards Center, https://doi.org/10.15780/G2F08J | 2010-2025 |
| Altitude | SRTM (exportada pelo Google Earth Engine) | estática |
| NDVI | MODIS (exportado pelo Google Earth Engine) | 2010-2025 |
| Uso e cobertura da terra | MapBiomas Coleção 10, https://brasil.mapbiomas.org | 2010-2024 |
| Limites do estado e mesorregiões | IBGE | 2020 |

- `dados_tratados/`: bases já processadas (20.078 pixels, período e painel anual). Bastam para rodar a análise a partir do script 03a. As colunas de temperatura mínima não incluem 2014 e não são usadas no artigo.
- `geo_novo/shapefiles/`: limites de MG e das mesorregiões (IBGE).
- Rasters do MapBiomas (cerca de 1,6 GB, não versionados): baixe a Coleção 10, recorte cada ano para Minas Gerais e salve como `dados_brutos/mapbiomas_tratado/mapbiomas_mg_AAAA.tif` (2010 a 2024). Outra pasta pode ser indicada com a variável de ambiente `GEO_MAPBIOMAS_DIR`. O uso do solo de 2024 é usado como aproximação para 2025.
- `dados_brutos/LEIAME.md` descreve todos os arquivos brutos usados pelos scripts 01 e 02.

## Como rodar

Requer R >= 4.2. As dependências estão em `renv.lock`:

```r
install.packages("renv")
renv::restore()
```

Na raiz do repositório:

```
Rscript RODAR_TUDO.R
```

O script roda 03a a 05c, cada um em uma sessão nova do R, e grava saídas e logs em `resultados/`. Para refazer as bases a partir dos dados brutos, defina antes `GEO_REFAZER_BASES=1`. O download do CHIRTS-ERA5 (`01_baixar_dados.py`) requer Python 3 com `requests`, `numpy`, `pandas`, `geopandas` e `rasterio`.

| Script | Conteúdo |
|---|---|
| `00_config.R` | caminhos, semente, parâmetros da krigagem e legenda do MapBiomas; carrega `R/funcoes.R` |
| `01_baixar_dados.py` | download do CHIRTS-ERA5 mensal (Tmax e Tmin) recortado para MG |
| `02_organizar_dados.R` | bases do período e anual, com altitude e NDVI |
| `03a_estrutura_espacial.R` | estatísticas descritivas, tendência por stepAIC, VIF, variografia, anisotropia |
| `03b_predicao_e_validacao.R` | KED local com validação cruzada aleatória e em blocos espaciais, mapa final, métricas adicionais e regression-kriging nos mesmos folds |
| `04_temporal_e_uso_do_solo.R` | inclinação de Sen e Mann-Kendall por pixel com FDR, krigagem do NDVI, série do MapBiomas, associação uso do solo x temperatura |
| `05a_robustez_temporal.R` | pré-branqueamento, significância de campo, poder, bootstrap por blocos e permutação das correlações |
| `05b_robustez_validacao.R` | sensibilidade da validação cruzada |
| `05c_incerteza_e_figuras.R` | mapas de incerteza, diagnósticos da validação cruzada e mapa de isotermas da tendência |

Semente 42. Blocos espaciais de 100 km, dez folds (`GEO_BLOCO=texto` roda a sensibilidade com blocos maiores).

## Principais resultados

| Validação cruzada em blocos espaciais | RMSE (°C) | R² |
|---|---|---|
| KED local (filtrado) | 2,184 | 0,437 |
| Regression-kriging | 0,418 | 0,952 |

Inclinação de Sen mediana da temperatura máxima: 0,016 °C por ano, sem pixel significativo após a correção por FDR.

## Licença

Código sob a licença MIT (ver `LICENSE`). Os dados de entrada seguem os termos dos provedores originais.

"""Baixa Tmax e Tmin mensais do CHIRTS-ERA5 (0,05°) recortadas para Minas Gerais.

Lê os GeoTIFFs mensais direto do servidor do Climate Hazards Center, recorta
pelo contorno do estado (malha do IBGE) e acrescenta cada mês ao arquivo
dados_brutos/chirts_pixels_tmax_tmin_mg.csv (lon, lat, ano, mes, tmax, tmin).
Meses já gravados são pulados, então o script pode ser interrompido e retomado.

As demais fontes (NDVI, altitude, grade de 5 km e MapBiomas) estão descritas
em dados_brutos/LEIAME.md.

Uso: python 01_baixar_dados.py   (na raiz do repositório)
Requer: requests, numpy, pandas, geopandas, rasterio
"""

import os
import time

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
import rasterio.mask
import requests

ANOS = range(2010, 2026)
MESES = range(1, 13)
SAIDA = os.path.join("dados_brutos", "chirts_pixels_tmax_tmin_mg.csv")
URL_CHIRTS = ("/vsicurl/https://data.chc.ucsb.edu/experimental/CHIRTS-ERA5/{var}/tifs/monthly/"
              "CHIRTS-ERA5.monthly_{Var}.{ano}.{mes:02d}.tif")
URL_MG = ("https://servicodados.ibge.gov.br/api/v3/malhas/estados/31"
          "?formato=application/vnd.geo+json&resolucao=5")
PAUSA_S = 2  # intervalo entre requisições ao servidor do CHC

GDAL_ENV = dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", CPL_VSIL_CURL_ALLOWED_EXTENSIONS="tif",
                VSI_CACHE=True, GDAL_HTTP_TIMEOUT=60, GDAL_HTTP_RETRIES=3)


def contorno_mg():
    feicoes = requests.get(URL_MG, timeout=30).json()["features"]
    return gpd.GeoDataFrame.from_features(feicoes, crs="EPSG:4326").geometry


def meses_concluidos():
    if not os.path.exists(SAIDA):
        return set()
    df = pd.read_csv(SAIDA, usecols=["ano", "mes"])
    return set(zip(df["ano"], df["mes"]))


def recortar(var, ano, mes, geometria):
    """Devolve a matriz recortada e a transformação afim de uma variável e mês."""
    url = URL_CHIRTS.format(var=var, Var=var.capitalize(), ano=ano, mes=mes)
    with rasterio.open(url) as src:
        img, transf = rasterio.mask.mask(src, geometria, crop=True, filled=True, nodata=np.nan)
    return img[0], transf


def pixels_validos(tmax, tmin, transf, ano, mes):
    """Converte as matrizes em tabela, descartando valores ausentes ou fisicamente implausíveis."""
    ok = (~np.isnan(tmax) & ~np.isnan(tmin) & (tmax > tmin)
          & (tmax >= 0) & (tmax <= 50) & (tmin >= -5) & (tmin <= 35))
    linhas, colunas = np.where(ok)
    lon, lat = transf * (colunas + 0.5, linhas + 0.5)
    return pd.DataFrame({
        "lon": np.round(lon, 4), "lat": np.round(lat, 4), "ano": ano, "mes": mes,
        "tmax": np.round(tmax[linhas, colunas], 4), "tmin": np.round(tmin[linhas, colunas], 4),
    })


def main():
    os.makedirs(os.path.dirname(SAIDA), exist_ok=True)
    geometria = contorno_mg()
    feitos = meses_concluidos()
    with rasterio.Env(**GDAL_ENV):
        for ano in ANOS:
            for mes in MESES:
                if (ano, mes) in feitos:
                    continue
                time.sleep(PAUSA_S)
                try:
                    tmax, transf = recortar("tmax", ano, mes, geometria)
                    tmin, _ = recortar("tmin", ano, mes, geometria)
                except rasterio.errors.RasterioIOError as erro:
                    print(f"{ano}-{mes:02d}: falha no download ({erro}); rode de novo para tentar outra vez")
                    continue
                df = pixels_validos(tmax, tmin, transf, ano, mes)
                df.to_csv(SAIDA, mode="a", header=not os.path.exists(SAIDA), index=False)
                print(f"{ano}-{mes:02d}: {len(df)} pixels")


if __name__ == "__main__":
    main()

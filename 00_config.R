# 00_config.R
# Configuração comum: diretórios, semente, parâmetros da krigagem, legenda do
# MapBiomas e funções auxiliares. É carregado no início de todos os scripts.
#
# Variáveis de ambiente opcionais
#   GEO_PROJECT_DIR  pasta com dados_tratados/, dados_brutos/ e geo_novo/
#                    (padrão: procurada a partir da pasta do código)
#   GEO_OUTPUT_DIR   pasta das saídas (padrão: resultados)
#   GEO_MAPBIOMAS_DIR pasta com mapbiomas_mg_AAAA.tif (padrão: dados_brutos/mapbiomas_tratado)
#   GEO_BLOCO        regra do bloco da validação cruzada: "original" ou "texto"

# ---- Diretórios ----
if (!exists("DIR_CODIGO")) DIR_CODIGO <- Sys.getenv("DIR_CODIGO", unset = getwd())
DIR_CODIGO <- normalizePath(DIR_CODIGO, winslash = "/", mustWork = TRUE)

procurar_raiz_projeto <- function(inicio) {
  d <- normalizePath(inicio, winslash = "/", mustWork = TRUE)
  for (i in 1:6) {
    if (dir.exists(file.path(d, "dados_tratados")) && dir.exists(file.path(d, "geo_novo"))) return(d)
    pai <- dirname(d)
    if (pai == d) break
    d <- pai
  }
  inicio
}

DIR_PROJETO <- Sys.getenv("GEO_PROJECT_DIR", unset = "")
if (DIR_PROJETO == "") DIR_PROJETO <- procurar_raiz_projeto(DIR_CODIGO)
DIR_PROJETO <- normalizePath(DIR_PROJETO, winslash = "/", mustWork = TRUE)
setwd(DIR_PROJETO)

DIR_RESULTADOS <- Sys.getenv("GEO_OUTPUT_DIR", unset = "resultados")

caminho_resultado <- function(...) file.path(DIR_RESULTADOS, ...)

criar_saida <- function(nome) {
  d <- caminho_resultado(nome)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

# ---- Arquivos de entrada ----
ARQ_BASE_PERIODO <- "dados_tratados/base_temp_periodo_com_altNDVI.rds"
ARQ_BASE_ANUAL   <- "dados_tratados/base_temp_2010-2025_anual_com_altNDVI.rds"
SHP_MG   <- "geo_novo/shapefiles/MG_UF_2020/MG_UF_2020.shp"
SHP_MESO <- "geo_novo/shapefiles/meso_mg/meso_mg.shp"
DIR_MAPBIOMAS <- Sys.getenv("GEO_MAPBIOMAS_DIR", unset = "dados_brutos/mapbiomas_tratado")
arquivo_mapbiomas <- function(ano) file.path(DIR_MAPBIOMAS, sprintf("mapbiomas_mg_%d.tif", ano))

# Pastas de saída lidas por mais de um script
DIR_KED      <- "01_tmax_media_decada"
DIR_TENDENCIA <- "02_tendencia_10_25"
DIR_COMPLEMENTARES <- "05_analises_complementares"

# ---- Parâmetros da análise ----
SEED_GLOBAL <- 42L
N_FOLDS <- 10

# KED local: vizinhança com busca por quadrante e piso mínimo de vizinhos
NMAX <- 40
OMAX <- 10   # pontos por quadrante (4 x 10 = NMAX)
NMIN <- 24   # abaixo disso a predição fica NA em vez de extrapolar
FILTRO_RESIDUO_IMPLAUSIVEL_C <- 20   # |resíduo| acima disso é impossível para Tmax em MG

# Regression-kriging do resíduo
NMAX_RK <- 40
NMIN_RK <- 5

# Lado do bloco da validação cruzada espacial
#   "original" (artigo): max(100 km, 1,5 x parâmetro de alcance) = 100 km
#   "texto"            : max(100 km, 1,5 x alcance prático), sensibilidade
REGRA_BLOCO <- Sys.getenv("GEO_BLOCO", unset = "original")
stopifnot(REGRA_BLOCO %in% c("texto", "original"))

tamanho_bloco_espacial <- function(fit_vgm) {
  alcance <- if (REGRA_BLOCO == "texto") alcance_pratico_vgm(fit_vgm) else fit_vgm$range[2]
  max(100000, 1.5 * alcance)
}

# Modelos de variograma candidatos (o de menor SQM é escolhido)
MODELOS_VARIOGRAMA <- list(
  list(model = "Mat", nome = "Matérn (k=1.5)", kappa = 1.5),
  list(model = "Mat", nome = "Matérn (k=1.0)", kappa = 1.0),
  list(model = "Exp", nome = "Exponencial",   kappa = NULL),
  list(model = "Sph", nome = "Esférico",      kappa = NULL),
  list(model = "Gau", nome = "Gaussiano",     kappa = NULL)
)

# ---- MapBiomas Coleção 10 ----
LEGENDA_MAPBIOMAS <- data.frame(
  id = c(1, 3, 4, 5, 6, 49, 10, 11, 12, 32, 29, 50, 14, 15, 18, 19, 39, 20, 40, 62, 41,
         36, 46, 47, 35, 48, 9, 21, 22, 23, 24, 30, 25, 26, 33, 31, 27,
         7, 77, 84, 75, 91),
  classe_nome = c("Floresta", "Formação Florestal", "Formação Savânica", "Mangue",
                  "Floresta Alagável", "Restinga Arbórea", "Vegetação Herbácea e Arbustiva",
                  "Campo Alagado e Área Pantanosa", "Formação Campestre", "Apicum",
                  "Afloramento Rochoso", "Restinga Herbácea", "Agropecuária", "Pastagem",
                  "Agricultura", "Lavoura Temporária", "Soja", "Cana", "Arroz", "Algodão",
                  "Outras Lavouras Temporárias", "Lavoura Perene", "Café", "Citrus",
                  "Dendê (Palma de Óleo)", "Outras Lavouras Perenes", "Silvicultura",
                  "Mosaico de Usos", "Área não Vegetada", "Praia, Duna e Areal",
                  "Área Urbanizada", "Mineração", "Outras Áreas não Vegetadas",
                  "Corpo D'água", "Rio, Lago e Oceano", "Aquicultura", "Não observado",
                  "Savana Alagada", "Formação Herbácea Arbustiva", "Marisma",
                  "Usina Fotovoltaica", "Parque Eólico"),
  stringsAsFactors = FALSE
)

# Agregação usada na tabela de uso do solo e nas correlações do artigo
CATEGORIAS_USO <- list(
  Formacao_Florestal = 3,
  Formacao_Savanica  = 4,
  Pastagem           = 15,
  Mosaico_de_Usos    = 21,
  Lavouras_Perenes   = c(46, 47, 35, 48),
  Lavouras_Anuais    = c(39, 20, 40, 62, 41),
  Soja               = 39,
  Cafe               = 46,
  Silvicultura       = 9,
  Area_Urbanizada    = 24,
  Area_Nao_Vegetada  = c(23, 30, 25)
)

# ---- Funções auxiliares ----
verificar_pacotes <- function(pacotes) {
  faltam <- pacotes[!vapply(pacotes, requireNamespace, logical(1), quietly = TRUE)]
  if (length(faltam) > 0) {
    stop("Pacotes ausentes: ", paste(faltam, collapse = ", "),
         "\nInstale com install.packages(c(",
         paste0("\"", faltam, "\"", collapse = ", "), "))", call. = FALSE)
  }
  invisible(TRUE)
}

source(file.path(DIR_CODIGO, "R", "funcoes.R"))

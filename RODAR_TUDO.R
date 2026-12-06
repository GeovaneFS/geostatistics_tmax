# RODAR_TUDO.R
# Executa o pipeline completo, cada script em uma sessão nova do R, com log em
# resultados/logs. Na raiz do repositório: Rscript RODAR_TUDO.R
#
# As bases de dados_tratados/ já acompanham o repositório. Para refazê-las a
# partir dos dados brutos, rode antes Sys.setenv(GEO_REFAZER_BASES = "1").

if (!file.exists("00_config.R")) stop("Defina o diretório de trabalho na raiz do repositório.")

dir_mapbiomas <- Sys.getenv("GEO_MAPBIOMAS_DIR", unset = "dados_brutos/mapbiomas_tratado")
rasters_mapbiomas <- file.path(dir_mapbiomas, sprintf("mapbiomas_mg_%d.tif", 2010:2024))
faltam <- rasters_mapbiomas[!file.exists(rasters_mapbiomas)]
if (length(faltam) > 0) stop("Faltam rasters do MapBiomas:\n", paste(faltam, collapse = "\n"))

scripts <- c(
  "02_organizar_dados.R",
  "03a_estrutura_espacial.R",
  "03b_predicao_e_validacao.R",
  "04_temporal_e_uso_do_solo.R",
  "05a_robustez_temporal.R",
  "05b_robustez_validacao.R",
  "05c_incerteza_e_figuras.R"
)
if (Sys.getenv("GEO_REFAZER_BASES") != "1") scripts <- setdiff(scripts, "02_organizar_dados.R")

rscript <- file.path(R.home("bin"), "Rscript")
dir_logs <- file.path(Sys.getenv("GEO_OUTPUT_DIR", unset = "resultados"), "logs")
dir.create(dir_logs, recursive = TRUE, showWarnings = FALSE)

for (s in scripts) {
  message("==== ", s, "  ", format(Sys.time(), "%H:%M:%S"))
  log <- file.path(dir_logs, sub("\\.R$", ".txt", s))
  if (system2(rscript, s, stdout = log, stderr = log) != 0) stop("Falhou em ", s, ". Veja ", log)
}
message("Concluído. Saídas em ", dirname(dir_logs))

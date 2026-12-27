# =============================================================================
# run_all.R  ·  PUNTO DE ENTRADA ÚNICO
# Estudio de simulación ADEMP · Predicción de BCRL · RL vs RF vs XGBoost
# -----------------------------------------------------------------------------
# USO (abrir R/RStudio con el directorio de trabajo en esta carpeta):
#
#   PASO 1 · PILOTO (obligatorio la primera vez)
#     - En R/00_config.R poner  modo_piloto = TRUE
#     - source("run_all.R")
#     - Revisar: tablas_piloto/tabla_dgm_verificacion.csv y la salida de
#       informe_piloto() (tiempo previsto y nº de réplicas necesario).
#
#   PASO 2 · SIMULACIÓN COMPLETA
#     - En R/00_config.R poner  modo_piloto = FALSE
#     - source("run_all.R")
#     - Si se interrumpe, volver a lanzar: los escenarios terminados se saltan.
#
#   Salidas: resultados/ (.rds por escenario), tablas/ (.csv), figuras/ (.png)
# =============================================================================

source("R/00_config.R")    # paquetes, parámetros, escenarios, predictores
source("R/01_dgm.R")       # D: mecanismo generador de datos
source("R/02_modelos.R")   # M: RL, RF, XGBoost
source("R/03_metricas.R")  # E: métricas por réplica
source("R/04_simulacion.R")# ejecución en paralelo con checkpoints
source("R/05_analisis.R")  # P: medidas de rendimiento, OE3, OE4, figuras
source("R/06_ilustracion.R") # Ilustración de una réplica concreta
source("R/08_calibracion.R") # Curvas de calibración (complemento de OE2)

# Trazabilidad: versiones de R y paquetes (anexo de la memoria / GitHub)
writeLines(capture.output(sessionInfo()),
           file.path(CONFIG$dir_resultados, "sessionInfo.txt"))

# 1) Mecanismo generador: interceptos + conjuntos de validación (se cachea)
dgm <- preparar_dgm()

# 2) Verificación del DGM (prevalencia realizada, AUC del oráculo, EPV).
#    Se detiene si algún escenario incumple los criterios de diseño de 01_dgm.R.
ver <- verificar_dgm(dgm)
print(ver)
fuera <- ver$auc_oraculo < 0.74 | ver$auc_oraculo > 0.77 |
  abs(ver$prevalencia_val - ver$prevalencia) > 0.01
if (any(fuera)) {
  stop("DGM fuera de rango en: ", paste(ver$etiqueta[fuera], collapse = ", "),
       ". Revisa tabla_dgm_verificacion.csv antes de simular.")
}

# 3) Simulación (12 escenarios × n_sim réplicas × 3 modelos)
inicio <- Sys.time()
ejecutar_todos(dgm)
message("Tiempo total: ", format(round(difftime(Sys.time(), inicio, units = "hours"), 2)))

# 4) Si es el piloto: estimación de tiempos y nº de réplicas necesario
if (CONFIG$modo_piloto) informe_piloto()

# 5) Análisis, tablas y figuras
salida <- analizar()

# 6) Curvas de calibración: primeras 20 réplicas de cada escenario,
#    regeneradas con su semilla (complemento de OE2)
cal <- curvas_calibracion(dgm, n_rep = 20)

# 7) Ilustración: réplica 1 del escenario E12 (Anexo II)
ilus <- ilustrar_replica(dgm, id_escenario = 12, replica = 1)

# 8) Tablas formateadas para la memoria
tablas_memoria()
# =============================================================================
# 00_config.R
# Configuración global del estudio de simulación (marco ADEMP)
# -----------------------------------------------------------------------------
# Este archivo NO ejecuta la simulación. Solo:
#   1) carga (e instala si faltan) los paquetes necesarios,
#   2) define los parámetros globales (nº de réplicas, semillas, carpetas...),
#   3) define los nombres de las variables predictoras que verán los modelos,
#   4) fija los niveles de n (270 y 440) y calcula el n mínimo de Riley solo
#      como referencia (salida en tablas/),
#   5) define la rejilla factorial de 12 escenarios (2 n × 2 prevalencias × 3
#      niveles de complejidad estructural).
# =============================================================================

# ---- 1. Paquetes ------------------------------------------------------------
# ranger       -> Random Forest 
# xgboost      -> XGBoost (gradient boosting)
# future,
# future.apply -> paralelización de las réplicas (multisesión: válido en Windows)
# data.table
# ggplot2
# pmsampsize   -> tamaño muestral mínimo según Riley et al. (BMJ 2020)
paquetes <- c("ranger", "xgboost", "future", "future.apply", "data.table",
              "ggplot2", "pmsampsize")

faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan) > 0) install.packages(faltan)
invisible(lapply(paquetes, library, character.only = TRUE))

# ---- 2. Parámetros globales -------------------------------------------------
CONFIG <- list(
  # Nº de réplicas por escenario. Adecuación verificada con el MCSE en
  # informe_piloto() (04_simulacion.R).
  n_sim          = 1000,

  # Modo piloto: ejecuta pocas réplicas para medir tiempos y estimar el MCSE
  # La primera vez que se ejecute, se pone modo_piloto = TRUE.
  modo_piloto    = FALSE,
  n_sim_piloto   = 20,

  # Tamaño del conjunto de validación independiente (uno fijo por escenario).
  n_val          = 20000,

  # Tamaño de la superpoblación usada SOLO para calibrar el intercepto de cada
  # escenario (prevalencia marginal del 20 % o 25 % con error despreciable).
  n_super        = 200000,

  # Semilla base. Los resultados son reproducibles con independencia del nº de
  # núcleos o del orden en que se ejecuten las réplicas.
  semilla_base   = 20261023,

  # Desviación típica del componente latente NO observado (heterogeneidad /
  # "ruido") en el nivel 3 de complejidad.
  sigma_latente  = 1.5,

  # Nº de nodos de cuadratura para integrar el componente latente al calcular
  # el riesgo verdadero P(Y=1 | X observadas) en el nivel 3.
  n_quad         = 60,

  # Nº de procesos en paralelo.
  n_workers      = max(1, parallel::detectCores(logical = TRUE) - 2),

  # Criterio de "ventaja consistente" (OE3): proporción mínima de réplicas en
  # las que un modelo mejora a la RL (además de que el IC 95 % de Monte Carlo
  # de la diferencia media excluya el 0).  Preespecificado antes del análisis
  # (versión sim-v1.0).
  umbral_consistencia = 0.70,

  # Carpetas de salida
  dir_resultados = "resultados",
  dir_tablas     = "tablas",
  dir_figuras    = "figuras"
)

# En modo piloto se usan pocas réplicas y carpetas separadas.
if (CONFIG$modo_piloto) {
  CONFIG$n_sim          <- CONFIG$n_sim_piloto
  CONFIG$dir_resultados <- paste0(CONFIG$dir_resultados, "_piloto")
  CONFIG$dir_tablas     <- paste0(CONFIG$dir_tablas, "_piloto")
  CONFIG$dir_figuras    <- paste0(CONFIG$dir_figuras, "_piloto")
}

for (d in c(CONFIG$dir_resultados, CONFIG$dir_tablas, CONFIG$dir_figuras)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# ---- 3. Predictores que reciben los modelos ---------------------------------
# 10 variables clínicas + 2 variables de ruido puro (sin efecto real),
# para reproducir la situación habitual de incluir predictores candidatos
# sin asociación verdadera.
PREDICTORES <- c("edad", "imc", "n_ganglios", "n_positivos",
                 "qt_neoadyuvante", "taxanos", "rt_regional",
                 "hta", "diabetes", "seroma",
                 "ruido1", "ruido2")

# ---- 4. Tamaño muestral -----------------------------------------------------
# Niveles de n fijados en el protocolo (rango de incertidumbre declarado):
# 270 y 440. Justificación: Memoria §X.X.
# El n mínimo de Riley et al. (BMJ 2020) se calcula SOLO como referencia para
# situar ambos niveles respecto a ese criterio; no define el diseño.
N_NIVELES <- c(270, 440)

CONFIG$c_anticipado <- 0.75
CONFIG$shrinkage    <- 0.90
CONFIG$prevalencias <- c(0.20, 0.25)

calcular_n_riley <- function(prevalencia) {
  salida <- NULL
  # pmsampsize imprime una tabla por consola; se captura para guardarla
  texto <- capture.output(
    salida <- pmsampsize::pmsampsize(type        = "b",
                                     cstatistic  = CONFIG$c_anticipado,
                                     parameters  = length(PREDICTORES),
                                     prevalence  = prevalencia,
                                     shrinkage   = CONFIG$shrinkage)
  )
  if (is.null(salida$sample_size)) {
    stop("pmsampsize no devolvió 'sample_size'. Revisa la versión instalada ",
         "(se necesita >= 1.1.0 para el argumento 'cstatistic').")
  }
  list(n = salida$sample_size, texto = texto)
}

riley   <- lapply(CONFIG$prevalencias, calcular_n_riley)
N_RILEY <- vapply(riley, `[[`, numeric(1), "n")   # uno por prevalencia

# Se guarda la salida completa de pmsampsize (anexo de la memoria)
writeLines(unlist(lapply(seq_along(riley), function(i)
  c(sprintf("=== Prevalencia %.2f ===", CONFIG$prevalencias[i]), riley[[i]]$texto, ""))),
  file.path(CONFIG$dir_tablas, "pmsampsize_salida.txt"))
message(sprintf("n de referencia Riley: %s (prevalencias %s) | niveles del diseño: %s",
                paste(N_RILEY, collapse = " / "),
                paste(CONFIG$prevalencias, collapse = " / "),
                paste(N_NIVELES, collapse = " y ")))

# ---- 5. Diseño factorial: 12 escenarios (2 × 2 × 3) -------------------------
# n           : 270 y 440 (rango de incertidumbre del protocolo original)
# prevalencia : 20 % y 25 % (rango plausible de BCRL tras linfadenectomía)
# complejidad : 1 = lineal-aditiva
#               2 = no lineal + 1 interacción
#               3 = no lineal + varias interacciones + ruido latente elevado
ESCENARIOS <- expand.grid(
  complejidad = 1:3,
  prevalencia = CONFIG$prevalencias,
  n           = N_NIVELES
)
ESCENARIOS <- ESCENARIOS[, c("n", "prevalencia", "complejidad")]
ESCENARIOS$id <- seq_len(nrow(ESCENARIOS))
ESCENARIOS$etiqueta <- sprintf("E%02d_n%d_p%02d_c%d",
                               ESCENARIOS$id, ESCENARIOS$n,
                               round(100 * ESCENARIOS$prevalencia),
                               ESCENARIOS$complejidad)

ETIQUETAS_COMPLEJIDAD <- c("1" = "Lineal-aditiva",
                           "2" = "No lineal + 1 interacción",
                           "3" = "No lineal + interacciones + c. latente")

# Métricas de rendimiento que se calculan (ver 03_metricas.R)

METRICAS <- c("auc", "pendiente_cal", "citl", "oe",
              "brier", "brier_escalado", "rmspe", "mae")

# Utilidad: convierte NULL / vacío en NA (para guardar avisos y errores)
a_texto <- function(x) {
  if (is.null(x) || length(x) == 0 || all(is.na(x))) return(NA_character_)
  paste(unique(x), collapse = " | ")
}

# =============================================================================
# 06_ilustracion.R
# Ilustración (NO forma parte de los resultados de la simulación): reproduce
# UNA réplica concreta de la simulación y muestra los coeficientes de la RL y
# la importancia de variables de RF y XGBoost en esa réplica.
# -----------------------------------------------------------------------------
# Usa la MISMA semilla que ejecutar_replica() (04_simulacion.R):
#   semilla_base + id_escenario * 100000 + réplica
# y el mismo tipo de RNG que los procesos paralelos (L'Ecuyer-CMRG), de modo
# que los datos de entrenamiento coinciden con los de esa réplica.
# Requiere haber cargado 00-05 y disponer de 'dgm' (preparar_dgm()).
# Uso:
#   ilus <- ilustrar_replica(dgm)            # escenario E12, réplica 1
# Salidas en tablas/: ilustracion_<etiqueta>_r<réplica>_coef_rl.csv,
#                     ilustracion_<etiqueta>_r<réplica>_importancia_rf.csv,
#                     ilustracion_<etiqueta>_r<réplica>_importancia_xgb.csv
# =============================================================================

ilustrar_replica <- function(dgm, id_escenario = 12, replica = 1) {
  esc     <- ESCENARIOS[id_escenario, ]
  semilla <- CONFIG$semilla_base + esc$id * 100000 + replica
  
  # Mismo tipo de RNG que en los procesos paralelos; se restaura al salir
  rng_previo <- RNGkind()
  on.exit(RNGkind(rng_previo[1], rng_previo[2], rng_previo[3]), add = TRUE)
  RNGkind("L'Ecuyer-CMRG")
  set.seed(semilla)
  
  d   <- simular_datos(esc$n, esc$complejidad, dgm[[id_escenario]]$b0)
  val <- dgm[[id_escenario]]$validacion
  
  # Se repite EXACTAMENTE la secuencia de ejecutar_replica() (ajustar y
  # predecir cada modelo en el mismo orden), porque predict() de ranger
  # consume números aleatorios de R; si se omite, XGBoost recibe otro estado
  # del generador y elige otros hiperparámetros.
  aj_rl  <- ajustar_rl(d);  invisible(predecir_rl(aj_rl, val))
  aj_rf  <- ajustar_rf(d);  invisible(predecir_rf(aj_rf, val))
  aj_xgb <- ajustar_xgb(d)
  
  # RL: coeficientes (escala log-odds) con IC 95 % de Wald
  cf <- summary(aj_rl$modelo)$coefficients
  coef_rl <- data.table::data.table(
    variable   = rownames(cf),
    estimacion = cf[, 1],
    ee         = cf[, 2],
    ic_inf     = cf[, 1] - 1.96 * cf[, 2],
    ic_sup     = cf[, 1] + 1.96 * cf[, 2],
    p_valor    = cf[, 4])
  
  # RF: mismos hiperparámetros elegidos por OOB en la réplica; se reajusta
  # solo para añadir la importancia por permutación (ajustar_rf() no la
  # calcula para ahorrar tiempo). Va después de XGBoost para no alterar la
  # secuencia aleatoria de la réplica.
  rf <- ranger::ranger(
    x = d[, PREDICTORES], y = factor(d$bcrl, levels = c(0, 1)),
    num.trees     = 500,
    mtry          = aj_rf$modelo$mtry,
    min.node.size = aj_rf$modelo$min.node.size,
    probability   = TRUE,
    importance    = "permutation",
    num.threads   = 1,
    seed          = semilla)
  imp_rf <- data.table::data.table(
    variable                = names(rf$variable.importance),
    importancia_permutacion = rf$variable.importance)
  data.table::setorder(imp_rf, -importancia_permutacion)
  
  # XGBoost: importancia por ganancia (sesgada hacia variables continuas)
  imp_xgb <- xgboost::xgb.importance(model = aj_xgb$modelo)
  
  # Guardado
  base <- file.path(CONFIG$dir_tablas,
                    sprintf("ilustracion_%s_r%d", esc$etiqueta, replica))
  data.table::fwrite(coef_rl, paste0(base, "_coef_rl.csv"))
  data.table::fwrite(imp_rf,  paste0(base, "_importancia_rf.csv"))
  data.table::fwrite(imp_xgb, paste0(base, "_importancia_xgb.csv"))
  
  message(sprintf("Ilustración (%s, réplica %d) guardada en '%s'.",
                  esc$etiqueta, replica, CONFIG$dir_tablas))
  invisible(list(datos = d, eventos = sum(d$bcrl), coef_rl = coef_rl,
                 importancia_rf = imp_rf, importancia_xgb = imp_xgb,
                 hiper_rf = aj_rf$hiper, hiper_xgb = aj_xgb$hiper))
}
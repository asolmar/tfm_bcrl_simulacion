# =============================================================================
# 04_simulacion.R
# Ejecución de la simulación: 12 escenarios × n_sim réplicas × 3 modelos
# -----------------------------------------------------------------------------
# Flujo:
#   1) preparar_dgm(): calibra el intercepto de cada escenario y genera su
#      conjunto de validación fijo (se guarda en disco y se reutiliza).
#   2) verificar_dgm(): tabla de comprobación del DGM (prevalencia realizada,
#      AUC y Brier del riesgo verdadero = techo alcanzable). Va a la memoria.
#   3) ejecutar_escenario(i): ejecuta en paralelo todas las réplicas de un
#      escenario y guarda un .rds por escenario (CHECKPOINT: si el archivo ya
#      existe, el escenario se salta; un corte de luz no obliga a repetir todo).
#   4) informe_piloto(): con los resultados del piloto, estima tiempo total y
#      nº de réplicas necesario según el error de Monte Carlo (MCSE).
# =============================================================================

# ---- 1. Preparación del DGM por escenario -----------------------------------
preparar_dgm <- function(forzar = FALSE) {
  archivo <- file.path(CONFIG$dir_resultados, "dgm_escenarios.rds")
  if (file.exists(archivo) && !forzar) return(readRDS(archivo))
  
  message("Calibrando interceptos y generando conjuntos de validación...")
  set.seed(CONFIG$semilla_base)
  superpoblacion <- generar_predictores(CONFIG$n_super)
  
  dgm <- vector("list", nrow(ESCENARIOS))
  for (i in seq_len(nrow(ESCENARIOS))) {
    esc <- ESCENARIOS[i, ]
    b0  <- calibrar_intercepto(superpoblacion, esc$complejidad, esc$prevalencia)
    # Misma semilla de validación para escenarios con el mismo DGM (misma
    # prevalencia y complejidad): el conjunto de validación es idéntico entre
    # niveles de n y el efecto de n no se confunde con el azar de la validación.
    j <- match(paste(esc$prevalencia, esc$complejidad),
               paste(ESCENARIOS$prevalencia, ESCENARIOS$complejidad))
    set.seed(CONFIG$semilla_base + 2e7 + j)
    validacion <- simular_datos(CONFIG$n_val, esc$complejidad, b0)
    dgm[[i]] <- list(b0 = b0, validacion = validacion)
    message(sprintf("  %s: b0 = %.4f", esc$etiqueta, b0))
  }
  saveRDS(dgm, archivo)
  dgm
}

# ---- 2. Verificación del DGM ------------------------------------------------
# El "oráculo" usa el riesgo verdadero como predicción: es el mejor
# rendimiento posible con las variables observadas.
verificar_dgm <- function(dgm) {
  tabla <- do.call(rbind, lapply(seq_len(nrow(ESCENARIOS)), function(i) {
    v <- dgm[[i]]$validacion
    m <- calcular_metricas(v$bcrl, v$riesgo_verdadero, v$riesgo_verdadero)
    eventos <- ESCENARIOS$n[i] * ESCENARIOS$prevalencia[i]   # eventos esperados en train
    data.frame(ESCENARIOS[i, c("id", "etiqueta", "n", "prevalencia", "complejidad")],
               b0                  = dgm[[i]]$b0,
               prevalencia_val     = mean(v$bcrl),
               riesgo_medio        = mean(v$riesgo_verdadero),
               riesgo_p05          = quantile(v$riesgo_verdadero, 0.05),
               riesgo_p95          = quantile(v$riesgo_verdadero, 0.95),
               auc_oraculo         = m[["auc"]],
               brier_oraculo       = m[["brier"]],
               eventos_esperados   = eventos,
               epv                 = eventos / length(PREDICTORES),  # eventos por variable
               row.names = NULL)
  }))
  write.csv(tabla, file.path(CONFIG$dir_tablas, "tabla_dgm_verificacion.csv"),
            row.names = FALSE)

  # Descriptivos de las predictoras (iguales en todos los escenarios):
  # útil para la tabla de "características de la población simulada".
  v <- dgm[[1]]$validacion[, PREDICTORES]
  desc <- data.frame(variable = PREDICTORES,
                     media    = sapply(v, mean),
                     de       = sapply(v, sd),
                     p25      = sapply(v, quantile, 0.25),
                     mediana  = sapply(v, median),
                     p75      = sapply(v, quantile, 0.75),
                     row.names = NULL)
  write.csv(desc, file.path(CONFIG$dir_tablas, "tabla_predictores_descriptivos.csv"),
            row.names = FALSE)

  # Matriz de correlaciones entre predictoras (para comprobar plausibilidad)
  write.csv(round(cor(v), 3),
            file.path(CONFIG$dir_tablas, "tabla_predictores_correlaciones.csv"))
  tabla
}

# ---- 3. Una réplica ---------------------------------------------------------
ejecutar_replica <- function(r, esc, dgm_esc) {
  # Semilla determinista por escenario y réplica -> reproducibilidad total.
  set.seed(CONFIG$semilla_base + esc$id * 100000 + r)
  train <- simular_datos(esc$n, esc$complejidad, dgm_esc$b0)
  val   <- dgm_esc$validacion

  filas <- lapply(names(MODELOS), function(nombre) {
    t0 <- proc.time()[["elapsed"]]
    salida <- tryCatch({
      ajuste <- MODELOS[[nombre]]$ajustar(train)
      p      <- MODELOS[[nombre]]$predecir(ajuste, val)
      list(met   = calcular_metricas(val$bcrl, p, val$riesgo_verdadero),
           aviso = ajuste$aviso, hiper = ajuste$hiper, error = NA_character_)
    }, error = function(e) {
      # Un fallo NO detiene la simulación: se registra y se cuenta después
      # (los fallos se reportan en la memoria, tal como recomienda ADEMP).
      list(met = metricas_vacias(), aviso = NA_character_,
           hiper = NA_character_, error = conditionMessage(e))
    })
    data.frame(escenario       = esc$id,
               replica         = r,
               modelo          = nombre,
               as.list(salida$met),
               eventos_train   = sum(train$bcrl),
               tiempo_s        = proc.time()[["elapsed"]] - t0,
               hiperparametros = a_texto(salida$hiper),
               aviso           = a_texto(salida$aviso),
               error           = a_texto(salida$error),
               stringsAsFactors = FALSE)
  })
  do.call(rbind, filas)
}

# ---- 4. Un escenario completo (en paralelo + checkpoint) --------------------
# Objetos que deben exportarse a cada proceso paralelo.
OBJETOS_GLOBALES <- c(
  "CONFIG", "PREDICTORES", "METRICAS", "a_texto",
  "generar_predictores", "predictor_lineal", "riesgo_verdadero", "simular_datos",
  "FORMULA_RL", "REJILLA_RF", "REJILLA_XGB", "crear_folds", "MODELOS",
  "ajustar_rl", "predecir_rl", "ajustar_rf", "predecir_rf",
  "ajustar_xgb", "predecir_xgb",
  "auc_rapido", "calcular_metricas", "metricas_vacias"
)

ejecutar_escenario <- function(i, dgm) {
  esc     <- ESCENARIOS[i, ]
  archivo <- file.path(CONFIG$dir_resultados, paste0(esc$etiqueta, ".rds"))
  if (file.exists(archivo)) {
    message(sprintf("[%s] ya existe -> se omite", esc$etiqueta))
    return(invisible(readRDS(archivo)))
  }

  message(sprintf("[%s] %d réplicas en %d procesos... (%s)",
                  esc$etiqueta, CONFIG$n_sim, CONFIG$n_workers, format(Sys.time(), "%H:%M")))
  t0 <- Sys.time()

  dgm_esc <- dgm[[i]]
  lista <- future.apply::future_lapply(
    seq_len(CONFIG$n_sim), ejecutar_replica,
    esc = esc, dgm_esc = dgm_esc,
    future.seed     = TRUE,   # evita avisos; la semilla real se fija dentro
    future.packages = c("ranger", "xgboost"),
    # Se declaran explícitamente los objetos que necesitan los procesos
    # paralelos: la detección automática no entra dentro de listas de
    # funciones (MODELOS), así que se añaden a mano.
    future.globals  = structure(TRUE, add = OBJETOS_GLOBALES)
  )
  res <- do.call(rbind, lista)
  saveRDS(res, archivo)

  message(sprintf("[%s] terminado en %.1f min | fallos: %d",
                  esc$etiqueta, as.numeric(difftime(Sys.time(), t0, units = "mins")),
                  sum(!is.na(res$error))))
  invisible(res)
}

ejecutar_todos <- function(dgm) {
  future::plan(future::multisession, workers = CONFIG$n_workers)
  on.exit(future::plan(future::sequential), add = TRUE)
  for (i in seq_len(nrow(ESCENARIOS))) ejecutar_escenario(i, dgm)
  invisible(NULL)
}

# ---- 5. Informe del piloto --------------------------------------------------
# A partir del piloto estima:
#  - tiempo total previsto (límite inferior: supone paralelización perfecta
#    y no incluye la simulación de los datos);
#  - nº de réplicas necesario para que el MCSE de cada métrica no supere una
#    precisión objetivo:  n_sim = (DE / MCSE_objetivo)^2  (Morris et al., 2019).
informe_piloto <- function(mcse_objetivo = c(auc = 0.002, pendiente_cal = 0.01,
                                             rmspe = 0.001, brier_escalado = 0.002),
                           n_sim_final = 1000) {
  archivos <- list.files(CONFIG$dir_resultados, pattern = "^E\\d+.*\\.rds$",
                         full.names = TRUE)
  res <- do.call(rbind, lapply(archivos, readRDS))

  seg_replica <- tapply(res$tiempo_s, res$escenario, sum) /
                 tapply(res$replica, res$escenario, function(x) length(unique(x)))
  horas <- sum(seg_replica) * n_sim_final / CONFIG$n_workers / 3600
  message(sprintf("Tiempo medio por réplica (3 modelos): %.1f s", mean(seg_replica)))
  message(sprintf("Tiempo previsto con %d réplicas y %d procesos: %.1f h",
                  n_sim_final, CONFIG$n_workers, horas))

  necesarias <- do.call(rbind, lapply(names(mcse_objetivo), function(m) {
    de <- aggregate(res[[m]], by = list(escenario = res$escenario, modelo = res$modelo),
                    FUN = sd, na.rm = TRUE)
    data.frame(metrica = m, de_maxima = max(de$x),
               mcse_objetivo = mcse_objetivo[[m]],
               n_sim_necesario = ceiling((max(de$x) / mcse_objetivo[[m]])^2))
  }))
  print(necesarias)
  write.csv(necesarias, file.path(CONFIG$dir_tablas, "piloto_nsim_necesario.csv"),
            row.names = FALSE)
  invisible(necesarias)
}

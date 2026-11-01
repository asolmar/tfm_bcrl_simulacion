# =============================================================================
# 02_modelos.R
# M de ADEMP: Methods (métodos que se comparan)
# -----------------------------------------------------------------------------
# Tres modelos, ajustados de forma HOMOGÉNEA en cada réplica:
#   RL  - Regresión logística con efectos principales lineales (la práctica
#         habitual en los modelos de BCRL publicados).
#   RF  - Random Forest probabilístico (ranger) con ajuste de hiperparámetros
#         por error out-of-bag (OOB).
#   XGB - XGBoost con ajuste de hiperparámetros por validación cruzada
#         estratificada de 5 particiones y parada temprana.
#
# Cada función ajustar_*() devuelve una lista con:
#   $modelo -> objeto ajustado
#   $aviso  -> avisos producidos (p. ej. separación en la RL) o NA
#   $hiper  -> hiperparámetros elegidos (texto) para documentarlos (TRIPOD+AI)
# Cada función predecir_*() devuelve la probabilidad predicha de BCRL.
# Todos usan 1 hilo: el paralelismo se hace a nivel de réplica (más eficiente).
# =============================================================================

FORMULA_RL <- as.formula(paste("bcrl ~", paste(PREDICTORES, collapse = " + ")))

# ---- 1. Regresión logística -------------------------------------------------
ajustar_rl <- function(train) {
  avisos <- character(0)
  # withCallingHandlers captura los avisos (p. ej. "fitted probabilities
  # numerically 0 or 1 occurred" = separación) sin detener la ejecución.
  fit <- withCallingHandlers(
    glm(FORMULA_RL, family = binomial(), data = train),
    warning = function(w) {
      avisos <<- c(avisos, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(modelo = fit, aviso = a_texto(avisos), hiper = NA_character_)
}

predecir_rl <- function(ajuste, nuevos) {
  as.numeric(predict(ajuste$modelo, newdata = nuevos, type = "response"))
}

# ---- 2. Random Forest -------------------------------------------------------
# Rejilla: mtry (nº de variables candidatas por división) × tamaño mínimo de
# nodo. Criterio de selección: error OOB de ranger (en bosques de
# probabilidad, basado en el Brier score; ver ?ranger). No requiere
# validación cruzada adicional.
REJILLA_RF <- expand.grid(mtry = c(2, 3, 4, 6), min.node.size = c(5, 10, 20))

ajustar_rf <- function(train, num_trees = 500, rejilla = REJILLA_RF) {
  x <- train[, PREDICTORES]
  y <- factor(train$bcrl, levels = c(0, 1))
  semilla <- sample.int(.Machine$integer.max, 1)   # reproducible vía set.seed

  mejor_error <- Inf
  mejor <- NULL
  mejor_i <- NA
  for (i in seq_len(nrow(rejilla))) {
    fit <- ranger::ranger(
      x = x, y = y,
      num.trees     = num_trees,
      mtry          = rejilla$mtry[i],
      min.node.size = rejilla$min.node.size[i],
      probability   = TRUE,     # bosque de probabilidad (no clasificación)
      num.threads   = 1,
      seed          = semilla
    )
    if (fit$prediction.error < mejor_error) {
      mejor_error <- fit$prediction.error
      mejor <- fit
      mejor_i <- i
    }
  }
  list(modelo = mejor, aviso = NA_character_,
       hiper = sprintf("mtry=%d; min.node.size=%d; error_oob=%.4f",
                       rejilla$mtry[mejor_i], rejilla$min.node.size[mejor_i],
                       mejor_error))
}

predecir_rf <- function(ajuste, nuevos) {
  pred <- predict(ajuste$modelo, data = nuevos[, PREDICTORES], num.threads = 1)
  as.numeric(pred$predictions[, "1"])   # probabilidad de la clase "1" (BCRL)
}

# ---- 3. XGBoost -------------------------------------------------------------
# Particiones estratificadas por desenlace: cada partición mantiene la
# prevalencia (importante con n pequeño y 20 % de eventos).
crear_folds <- function(y, k = 5) {
  grupo <- integer(length(y))
  for (clase in unique(y)) {
    pos <- which(y == clase)
    grupo[pos] <- sample(rep_len(seq_len(k), length(pos)))
  }
  unname(split(seq_along(y), grupo))   # lista de índices de test por partición
}

# Rejilla: profundidad máxima × peso mínimo por hoja. eta fija (0,05) y el
# nº de árboles se elige por parada temprana en la validación cruzada (80 %
# de los datos) y se reutiliza para reajustar con el 100 %.
REJILLA_XGB <- expand.grid(max_depth = c(2, 3, 4), min_child_weight = c(1, 5))

ajustar_xgb <- function(train, rejilla = REJILLA_XGB, eta = 0.05,
                        nrounds_max = 1000, k = 5, parada = 50) {
  X      <- as.matrix(train[, PREDICTORES])
  dtrain <- xgboost::xgb.DMatrix(data = X, label = train$bcrl)
  folds  <- crear_folds(train$bcrl, k)   # mismas particiones para toda la rejilla
  semilla <- sample.int(.Machine$integer.max, 1)   # reproducible vía set.seed

  resultados <- lapply(seq_len(nrow(rejilla)), function(i) {
    params <- list(
      objective        = "binary:logistic",
      eval_metric      = "logloss",
      eta              = eta,
      max_depth        = rejilla$max_depth[i],
      min_child_weight = rejilla$min_child_weight[i],
      subsample        = 0.8,
      colsample_bytree = 0.8,
      nthread          = 1,
      seed             = semilla
    )
    cv <- xgboost::xgb.cv(params = params, data = dtrain, nrounds = nrounds_max,
                          folds = folds, early_stopping_rounds = parada,
                          verbose = 0)
    # El registro de evaluación existe en todas las versiones de xgboost; se usa
    # directamente para no depender de cambios de API entre versiones (1.7 / 3.x).
    log <- as.data.frame(cv$evaluation_log)
    k_opt <- which.min(log$test_logloss_mean)
    list(params = params, nrounds = k_opt, logloss = log$test_logloss_mean[k_opt])
  })

  i_opt <- which.min(vapply(resultados, `[[`, numeric(1), "logloss"))
  opt   <- resultados[[i_opt]]
  fit   <- xgboost::xgb.train(params = opt$params, data = dtrain,
                              nrounds = opt$nrounds, verbose = 0)

  list(modelo = fit, aviso = NA_character_,
       hiper = sprintf("max_depth=%d; min_child_weight=%d; nrounds=%d; logloss_cv=%.4f",
                       opt$params$max_depth, opt$params$min_child_weight,
                       opt$nrounds, opt$logloss))
}

predecir_xgb <- function(ajuste, nuevos) {
  dnuevos <- xgboost::xgb.DMatrix(data = as.matrix(nuevos[, PREDICTORES]))
  as.numeric(predict(ajuste$modelo, dnuevos))
}

# ---- Registro de modelos ----------------------------------------------------
# Añadir un modelo nuevo (p. ej. RL con splines) = añadir una entrada aquí.
MODELOS <- list(
  RL  = list(ajustar = ajustar_rl,  predecir = predecir_rl),
  RF  = list(ajustar = ajustar_rf,  predecir = predecir_rf),
  XGB = list(ajustar = ajustar_xgb, predecir = predecir_xgb)
)

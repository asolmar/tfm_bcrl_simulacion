# =============================================================================
# 07_tablas_memoria.R
# Tablas listas para la memoria a partir de los CSV.
# -----------------------------------------------------------------------------
# No recalcula nada: solo lee tablas/, resume, redondea y formatea con coma
# decimal. Salida: tablas/memoria/*.csv (separador ";").
# Requiere haber cargado 00_config.R (CONFIG, ETIQUETAS_COMPLEJIDAD).
# Uso:
#   tablas_memoria()
# =============================================================================


tablas_memoria <- function(metricas_oe2 = c("auc", "pendiente_cal", "citl", "oe",
                                            "brier_escalado", "rmspe", "mae"),
                           metricas_clave = c("auc", "pendiente_cal",
                                              "brier_escalado", "rmspe")) {
  
  dir_mem <- file.path(CONFIG$dir_tablas, "memoria")
  dir.create(dir_mem, showWarnings = FALSE, recursive = TRUE)
  
  f <- function(x, d = 3) {
    out <- formatC(x, format = "f", digits = d, decimal.mark = ",")
    out[is.na(x)] <- "—"
    out
  }
  leer    <- function(nombre) data.table::fread(file.path(CONFIG$dir_tablas, nombre))
  guardar <- function(dt, nombre) {
    data.table::fwrite(dt, file.path(dir_mem, paste0(nombre, ".csv")),
                       sep = ";", bom = TRUE)
    nombre
  }
  txt_complejidad <- function(x) unname(ETIQUETAS_COMPLEJIDAD[as.character(x)])
  txt_prev        <- function(x) paste0(round(100 * x), " %")
  creadas <- character(0)
  
  # ---- T1. Verificación del DGM (OE1) --------------------------------------
  # Los escenarios con el mismo DGM comparten conjunto de validación, así que
  # basta una fila por combinación prevalencia × complejidad.
  dgm <- leer("tabla_dgm_verificacion.csv")
  t1 <- dgm[n == min(n)][order(prevalencia, complejidad),
                         .(Complejidad             = txt_complejidad(complejidad),
                           `Prevalencia objetivo`  = txt_prev(prevalencia),
                           `Intercepto (b0)`       = f(b0, 3),
                           `Prevalencia realizada` = paste0(f(100 * prevalencia_val, 1), " %"),
                           `AUC oráculo`           = f(auc_oraculo),
                           `Brier oráculo`         = f(brier_oraculo))]
  creadas <- c(creadas, guardar(t1, "T1_dgm_verificacion"))
  
  # ---- T2. Eventos esperados y EPV por escenario -----------------------------
  t2 <- unique(dgm[, .(n, prevalencia, eventos_esperados, epv)])[order(n, prevalencia),
                                                                 .(n, Prevalencia = txt_prev(prevalencia),
                                                                   `Eventos esperados` = f(eventos_esperados, 1),
                                                                   `EPV (12 predictores)` = f(epv, 1))]
  creadas <- c(creadas, guardar(t2, "T2_eventos_epv"))
  
  # ---- T3. Rendimiento por escenario y modelo (OE2) --------------------------
  # Valor central (media; mediana en la pendiente de calibración, por su
  # asimetría) y rango central del 95 % entre réplicas (p2,5; p97,5).
  rend <- leer("tabla_rendimiento.csv")
  rend[, central := data.table::fifelse(metrica == "pendiente_cal", mediana, media)]
  rend[, valor := sprintf("%s (%s; %s)", f(central), f(p025), f(p975))]
  for (m in metricas_oe2) {
    t3 <- data.table::dcast(rend[metrica == m], n + prevalencia + complejidad ~ modelo,
                            value.var = "valor")
    data.table::setorder(t3, n, prevalencia, complejidad)
    t3[, `:=`(prevalencia = txt_prev(prevalencia),
              complejidad = txt_complejidad(complejidad))]
    creadas <- c(creadas, guardar(t3, paste0("T3_oe2_", m)))
  }
  
  # MCSE máximo de cada métrica (precisión de la simulación, para Métodos)
  t3b <- rend[, .(`MCSE máximo` = f(max(mcse, na.rm = TRUE), 4),
                  `Réplicas válidas (mín.)` = min(n_validas)), by = metrica]
  creadas <- c(creadas, guardar(t3b, "T3b_oe2_mcse"))
  
  # ---- T4. Ventaja consistente frente a la RL (OE3) --------------------------
  ven <- leer("tabla_ventaja_vs_rl.csv")
  abrev <- c("Ventaja consistente del modelo ML" = "ML",
             "Ventaja consistente de la RL"      = "RL",
             "Sin ventaja consistente"           = "—")
  ven[, veredicto := unname(abrev[resultado])]
  
  # T4a: veredicto compacto (ML / RL / —) por escenario
  t4a <- data.table::dcast(ven[metrica %in% metricas_clave],
                           n + prevalencia + complejidad ~ metrica + comparacion,
                           value.var = "veredicto", sep = " · ")
  data.table::setorder(t4a, n, prevalencia, complejidad)
  t4a[, `:=`(prevalencia = txt_prev(prevalencia),
             complejidad = txt_complejidad(complejidad))]
  creadas <- c(creadas, guardar(t4a, "T4a_oe3_veredicto"))
  
  # T4b: detalle: ganancia media (IC 95 % Monte Carlo) y % de réplicas favorables
  ven[, detalle := sprintf("%s (%s; %s); %s %%", f(ganancia_media, 4), f(ic_inf, 4),
                           f(ic_sup, 4), f(100 * pct_favorable, 0))]
  for (m in metricas_clave) {
    t4b <- data.table::dcast(ven[metrica == m], n + prevalencia + complejidad ~ comparacion,
                             value.var = "detalle")
    data.table::setorder(t4b, n, prevalencia, complejidad)
    t4b[, `:=`(prevalencia = txt_prev(prevalencia),
               complejidad = txt_complejidad(complejidad))]
    creadas <- c(creadas, guardar(t4b, paste0("T4b_oe3_detalle_", m)))
  }
  
  # ---- T5. Influencia de cada factor (OE4) -----------------------------------
  # T5a: % de la variabilidad entre las 12 medias de escenario
  ve <- leer("tabla_var_entre_escenarios.csv")[metrica %in% metricas_clave]
  ve[termino == "Residuals", termino := "n:prevalencia:complejidad"]
  ve[, pct := f(100 * prop_var, 1)]
  t5a <- data.table::dcast(ve, comparacion + metrica ~ termino, value.var = "pct")
  creadas <- c(creadas, guardar(t5a, "T5a_oe4_var_entre_escenarios"))
  
  # T5b: eta² parcial (sobre las réplicas)
  et <- leer("tabla_eta2_factores.csv")[metrica %in% metricas_clave]
  et[, eta := f(eta2_parcial, 3)]
  t5b <- data.table::dcast(et, comparacion + metrica ~ termino, value.var = "eta")
  creadas <- c(creadas, guardar(t5b, "T5b_oe4_eta2_parcial"))
  
  # ---- T6. Ilustración de una réplica (anexo) --------------------------------
  arch <- list.files(CONFIG$dir_tablas, "^ilustracion_.*_coef_rl\\.csv$", full.names = TRUE)
  if (length(arch) > 0) {
    base <- sub("_coef_rl\\.csv$", "", arch[1])
    
    co <- data.table::fread(arch[1])
    es_int <- co$variable == "(Intercept)"
    t6a <- co[, .(Variable   = variable,
                  `β (log-odds)` = f(estimacion),
                  OR         = data.table::fifelse(es_int, "—", f(exp(estimacion), 2)),
                  `IC 95 % (OR)` = data.table::fifelse(
                    es_int, "—", sprintf("%s; %s", f(exp(ic_inf), 2), f(exp(ic_sup), 2))),
                  p          = data.table::fifelse(p_valor < 0.001, "<0,001", f(p_valor, 3)))]
    creadas <- c(creadas, guardar(t6a, "T6a_ilustracion_coef_rl"))
    
    rf <- data.table::fread(paste0(base, "_importancia_rf.csv"))
    xg <- data.table::fread(paste0(base, "_importancia_xgb.csv"))
    rf[, rango_rf := data.table::frank(-importancia_permutacion, ties.method = "min")]
    xg[, rango_xgb := data.table::frank(-Gain, ties.method = "min")]
    imp <- merge(rf, xg[, .(variable = Feature, Gain, rango_xgb)],
                 by = "variable", all = TRUE)
    data.table::setorder(imp, rango_rf)
    t6b <- imp[, .(Variable = variable,
                   `Importancia RF (permutación)` = f(importancia_permutacion, 4),
                   `Rango RF`  = rango_rf,
                   `Ganancia XGBoost` = f(Gain, 3),
                   `Rango XGBoost` = rango_xgb)]
    creadas <- c(creadas, guardar(t6b, "T6b_ilustracion_importancia"))
  }
  
  message("Tablas para la memoria en '", dir_mem, "':\n  ",
          paste(creadas, collapse = "\n  "))
  invisible(creadas)
}

# =============================================================================
# 08_calibracion.R
# Curvas de calibración (complemento de OE2)
# -----------------------------------------------------------------------------
# La simulación guarda solo las métricas de cada réplica, no las predicciones.
# Este script regenera las primeras n_rep réplicas de cada escenario con la
# MISMA semilla y la MISMA secuencia que ejecutar_replica() (04_simulacion.R),
# de modo que los modelos ajustados son idénticos a los de la simulación
# (se comprueba comparando la AUC con la guardada en resultados/).
# Para cada réplica y modelo, las predicciones en el conjunto de validación
# (n = 20.000) se agrupan en deciles de riesgo predicho y se calculan el riesgo
# medio predicho y la proporción observada de BCRL en cada decil. La curva de
# cada escenario y modelo es la media de las n_rep réplicas.
# Requiere haber cargado 00-05 y disponer de 'dgm' (preparar_dgm()).
# Uso:
#   cal <- curvas_calibracion(dgm, n_rep = 20)
# Salidas: tablas/tabla_calibracion_deciles.csv
#          figuras/fig_calibracion.png
#          resultados/calibracion_curvas.rds (checkpoint)
# =============================================================================

# ---- 1. Curva por deciles de riesgo predicho --------------------------------
deciles_calibracion <- function(y, p, n_grupos = 10) {
  d <- data.table::data.table(y = y, p = p)
  d[, grupo := ceiling(n_grupos * data.table::frank(p, ties.method = "first") / .N)]
  d[, .(pred_media = mean(p), obs = mean(y), n = .N), by = grupo][order(grupo)]
}

# ---- 2. Una réplica (misma semilla y secuencia que ejecutar_replica) --------
calibracion_replica <- function(r, esc, dgm_esc, n_grupos = 10) {
  RNGkind("L'Ecuyer-CMRG")                       # mismo RNG que los procesos paralelos
  set.seed(CONFIG$semilla_base + esc$id * 100000 + r)
  train <- simular_datos(esc$n, esc$complejidad, dgm_esc$b0)
  val   <- dgm_esc$validacion
  # Se ajusta y predice cada modelo en el mismo orden que en la simulación,
  # porque predict() de ranger consume números aleatorios.
  data.table::rbindlist(lapply(names(MODELOS), function(nombre) {
    ajuste <- MODELOS[[nombre]]$ajustar(train)
    p      <- MODELOS[[nombre]]$predecir(ajuste, val)
    curva  <- deciles_calibracion(val$bcrl, p, n_grupos)
    curva[, `:=`(escenario = esc$id, replica = r, modelo = nombre,
                 auc = auc_rapido(val$bcrl, p))]
    curva
  }))
}

# ---- 3. Etiquetas para las figuras ------------------------------------------
anadir_etiquetas <- function(d) {
  if ("n" %in% names(d)) d[, n := NULL]          # 'n' del decil choca con la 'n' del escenario
  d <- merge(d, data.table::as.data.table(ESCENARIOS), by.x = "escenario", by.y = "id")
  d[, complejidad_txt := factor(ETIQUETAS_COMPLEJIDAD[as.character(complejidad)],
                                levels = ETIQUETAS_COMPLEJIDAD)]
  d[, modelo := factor(modelo, levels = names(MODELOS))]
  d[, n_prev := sprintf("n = %d\nprev. = %d %%", n, round(100 * prevalencia))]
  d[]
}

# ---- 4. Ejecución, comprobación, tabla y figura -----------------------------
curvas_calibracion <- function(dgm, n_rep = 20, n_grupos = 10, forzar = FALSE) {
  archivo <- file.path(CONFIG$dir_resultados, "calibracion_curvas.rds")
  
  if (file.exists(archivo) && !forzar) {
    curvas <- readRDS(archivo)
  } else {
    future::plan(future::multisession, workers = CONFIG$n_workers)
    on.exit(future::plan(future::sequential), add = TRUE)
    curvas <- data.table::rbindlist(lapply(seq_len(nrow(ESCENARIOS)), function(i) {
      esc <- ESCENARIOS[i, ]
      message(sprintf("[%s] curvas de calibración (%d réplicas)...", esc$etiqueta, n_rep))
      data.table::rbindlist(future.apply::future_lapply(
        seq_len(n_rep), calibracion_replica,
        esc = esc, dgm_esc = dgm[[i]], n_grupos = n_grupos,
        future.seed     = TRUE,   # la semilla real se fija dentro
        future.packages = c("ranger", "xgboost", "data.table"),
        future.globals  = structure(TRUE, add = c(OBJETOS_GLOBALES,
                                                  "deciles_calibracion",
                                                  "calibracion_replica"))))
    }))
    saveRDS(curvas, archivo)
  }
  
  # Comprobación: la AUC de las réplicas regeneradas debe coincidir con la
  # guardada por la simulación (mismos datos y mismos modelos).
  res <- data.table::rbindlist(lapply(ESCENARIOS$etiqueta, function(e)
    data.table::as.data.table(readRDS(file.path(CONFIG$dir_resultados, paste0(e, ".rds"))))))
  comp <- merge(unique(curvas[, .(escenario, replica, modelo, auc)]),
                res[, .(escenario, replica, modelo = as.character(modelo), auc_sim = auc)],
                by = c("escenario", "replica", "modelo"))
  dif <- max(abs(comp$auc - comp$auc_sim))
  message(sprintf("Reproducibilidad: diferencia máxima de AUC frente a la simulación = %.2e (%d comparaciones)",
                  dif, nrow(comp)))
  if (dif > 1e-8) warning("Las réplicas regeneradas NO coinciden con la simulación.")
  
  # Curva media por escenario, modelo y decil
  media <- curvas[, .(pred_media = mean(pred_media), obs = mean(obs),
                      obs_p025 = quantile(obs, 0.025), obs_p975 = quantile(obs, 0.975)),
                  by = .(escenario, modelo, grupo)]
  media <- anadir_etiquetas(media)
  data.table::fwrite(media, file.path(CONFIG$dir_tablas, "tabla_calibracion_deciles.csv"))
  
  # Figura: curvas de cada réplica (finas) y curva media (gruesa)
  ind <- anadir_etiquetas(data.table::copy(curvas))
  lim <- max(c(media$pred_media, media$obs)) * 1.05
  g <- ggplot(media, aes(x = pred_media, y = obs, colour = modelo, shape = modelo)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", colour = "grey40") +
    geom_line(data = ind, aes(group = interaction(modelo, replica)),
              alpha = 0.08, linewidth = 0.3, show.legend = FALSE) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.8) +
    facet_grid(complejidad_txt ~ n_prev,
               labeller = labeller(complejidad_txt = partir_etiqueta)) +
    scale_colour_manual(values = COLORES_MODELO, labels = ETIQUETAS_MODELO) +
    scale_shape_manual(values = FORMAS_MODELO, labels = ETIQUETAS_MODELO) +
    scale_x_continuous(labels = scales::label_number(decimal.mark = ",")) +
    coord_equal(xlim = c(0, lim), ylim = c(0, lim)) +
    labs(x = "Riesgo predicho (media del decil)",
         y = "Proporción observada de BCRL", colour = "Modelo", shape = "Modelo") +
    tema_comun
  ggsave(file.path(CONFIG$dir_figuras, "fig_calibracion.png"),
         g, width = 16, height = 18, units = "cm", dpi = 300)
  
  message("Curvas de calibración guardadas en '", CONFIG$dir_figuras, "'.")
  invisible(list(curvas = curvas, media = media, dif_auc = dif))
}
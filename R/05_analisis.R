# =============================================================================
# 05_analisis.R
# P de ADEMP: Performance measures + análisis comparativo (OE2, OE3, OE4)
# -----------------------------------------------------------------------------
# Produce:
#   tablas/tabla_rendimiento.csv     -> OE2: media, SE empírico, MCSE e
#                                       intervalo 2,5-97,5 % de cada métrica,
#                                       por escenario y modelo
#   tablas/tabla_fallos.csv          -> fallos y avisos por escenario/modelo
#   tablas/tabla_ventaja_vs_rl.csv   -> OE3: ganancia pareada de RF y XGB frente
#                                       a RL, % réplicas favorables y criterio
#                                       de ventaja consistente
#   tablas/tabla_eta2_factores.csv   -> OE4: influencia relativa de n,
#                                       prevalencia y complejidad (η² parcial)
#   figuras/*.png                    -> figuras para el capítulo de Resultados
# =============================================================================

# ---- 0. Carga de resultados --------------------------------------------------
cargar_resultados <- function() {
  archivos <- list.files(CONFIG$dir_resultados, pattern = "^E\\d+.*\\.rds$",
                         full.names = TRUE)
  if (length(archivos) == 0) stop("No hay resultados en ", CONFIG$dir_resultados)
  res <- data.table::rbindlist(lapply(archivos, readRDS), fill = TRUE)
  esc <- data.table::as.data.table(ESCENARIOS)
  res <- merge(res, esc, by.x = "escenario", by.y = "id")
  res[, modelo := factor(modelo, levels = names(MODELOS))]
  res[, complejidad_txt := factor(ETIQUETAS_COMPLEJIDAD[as.character(complejidad)],
                                  levels = ETIQUETAS_COMPLEJIDAD)]
  res[]
}

ID_ESC <- c("escenario", "etiqueta", "n", "prevalencia", "complejidad", "complejidad_txt")

# ---- 1. Fallos y avisos ------------------------------------------------------
tabla_fallos <- function(res) {
  t <- res[, .(replicas          = .N,
               fallos            = sum(!is.na(error)),
               pct_fallos        = 100 * mean(!is.na(error)),
               replicas_con_aviso = sum(!is.na(aviso)),
               metricas_na        = sum(is.na(error) & (is.na(auc) |
                                        is.na(pendiente_cal) | is.na(citl))),
               eventos_train_med = median(eventos_train),
               eventos_train_min = min(eventos_train),
               tiempo_medio_s    = mean(tiempo_s)),
           by = c(ID_ESC, "modelo")]
  data.table::fwrite(t, file.path(CONFIG$dir_tablas, "tabla_fallos.csv"))
  t
}

# ---- 2. OE2: rendimiento por escenario y modelo ------------------------------
# Para cada métrica (estimando) se reporta:
#   media         -> estimación del valor esperado de la métrica
#   se_empirico   -> DE entre réplicas (variabilidad del rendimiento)
#   mcse          -> error estándar de Monte Carlo de la media = DE / sqrt(n_sim)
#                    (precisión de la propia simulación; Morris et al., 2019)
#   p025, p975    -> rango central del 95 % entre réplicas
pasar_a_largo <- function(res) {
  data.table::melt(res, id.vars = c(ID_ESC, "replica", "modelo"),
                   measure.vars = METRICAS,
                   variable.name = "metrica", value.name = "valor")
}

tabla_rendimiento <- function(largo) {
  t <- largo[!is.na(valor),
             .(media       = mean(valor),
               se_empirico = sd(valor),
               mcse        = sd(valor) / sqrt(.N),
               mediana     = median(valor),
               p025        = quantile(valor, 0.025),
               p975        = quantile(valor, 0.975),
               n_validas   = .N),
             by = c(ID_ESC, "modelo", "metrica")]
  data.table::setorderv(t, c("metrica", "escenario", "modelo"))
  data.table::fwrite(t, file.path(CONFIG$dir_tablas, "tabla_rendimiento.csv"))
  t
}

# ---- 3. OE3: ventaja frente a la regresión logística -------------------------
# Comparación PAREADA (misma réplica = mismos datos de entrenamiento), que
# elimina la variabilidad común y aumenta la precisión.
# "Ganancia" > 0 significa SIEMPRE que el modelo es mejor que la RL:
#   auc, brier_escalado      -> modelo - RL
#   brier, rmspe, mae       -> RL - modelo
#   pendiente_cal            -> |RL - 1| - |modelo - 1|   (cercanía a 1)
#   citl                     -> |RL| - |modelo|           (cercanía a 0)
#   oe                       -> |log RL| - |log modelo|   (cercanía a 1)
calcular_ganancia <- function(metrica, modelo, ref) {
  switch(metrica,
         auc            = modelo - ref,
         brier_escalado = modelo - ref,
         brier          = ref - modelo,
         rmspe          = ref - modelo,
         mae           = ref - modelo,
         pendiente_cal  = abs(ref - 1) - abs(modelo - 1),
         citl           = abs(ref) - abs(modelo),
         oe             = abs(log(ref)) - abs(log(modelo)),
         stop("Métrica desconocida: ", metrica))
}

ganancias_pareadas <- function(largo, referencia = "RL") {
  ancho <- data.table::dcast(largo, ... ~ modelo, value.var = "valor")
  otros <- setdiff(names(MODELOS), referencia)
  data.table::rbindlist(lapply(otros, function(m) {
    g <- ancho[, c(ID_ESC, "replica", "metrica", m, referencia), with = FALSE]
    data.table::setnames(g, c(m, referencia), c("valor_modelo", "valor_ref"))
    g[, comparacion := paste(m, "vs", referencia)]
    g[, ganancia := calcular_ganancia(as.character(.BY$metrica), valor_modelo, valor_ref),
      by = metrica]
    g[, diferencia_bruta := valor_modelo - valor_ref]
    g[]
  }))
}

tabla_ventaja <- function(gan, umbral = CONFIG$umbral_consistencia) {
  t <- gan[!is.na(ganancia),
           .(diferencia_media = mean(diferencia_bruta),
             ganancia_media   = mean(ganancia),
             mcse             = sd(ganancia) / sqrt(.N),
             pct_favorable    = mean(ganancia > 0),
             n_pares          = .N),
           by = c(ID_ESC, "comparacion", "metrica")]
  t[, ic_inf := ganancia_media - 1.96 * mcse]
  t[, ic_sup := ganancia_media + 1.96 * mcse]
  # Criterio de ventaja consistente (fijado antes del análisis, 00_config.R):
  #   IC 95 % de Monte Carlo excluye el 0  Y  % réplicas favorables >= umbral.
  t[, resultado := data.table::fcase(
        ic_inf > 0 & pct_favorable >= umbral,     "Ventaja consistente del modelo ML",
        ic_sup < 0 & pct_favorable <= 1 - umbral, "Ventaja consistente de la RL",
        default = "Sin ventaja consistente")]
  data.table::fwrite(t, file.path(CONFIG$dir_tablas, "tabla_ventaja_vs_rl.csv"))
  t
}

# ---- 4. OE4: influencia relativa de cada factor ------------------------------
# ANOVA de la ganancia de cada réplica sobre los 3 factores del diseño y sus
# interacciones dobles. Se reporta el η² parcial = SS_factor / (SS_factor +
# SS_residual): proporción de variabilidad explicada por cada factor.
# Con 12.000 réplicas los p-valores son casi siempre < 0,001 y NO informan de
# relevancia: interpretar la MAGNITUD de η². El residuo incluye la
# variabilidad entre réplicas, por lo que los umbrales de Cohen (1988) son
# solo orientativos; se complementa con la descomposición entre escenarios.
eta2_parcial <- function(df) {
  fit <- lm(ganancia ~ (factor(n) + factor(prevalencia) + factor(complejidad))^2,
            data = df)
  a   <- anova(fit)
  ss  <- a[["Sum Sq"]]
  k   <- length(ss)                     # última fila = residuos
  data.table::data.table(
    termino      = trimws(rownames(a)[-k]),
    eta2_parcial = ss[-k] / (ss[-k] + ss[k]),
    p_valor      = a[["Pr(>F)"]][-k])
}

tabla_eta2 <- function(gan) {
  t <- gan[!is.na(ganancia), eta2_parcial(.SD), by = .(comparacion, metrica)]
  t[, termino := gsub("factor\\((\\w+)\\)", "\\1", termino)]
  data.table::fwrite(t, file.path(CONFIG$dir_tablas, "tabla_eta2_factores.csv"))
  t
}

# OE4 (complemento): proporción de la variabilidad ENTRE las 12 medias de
# escenario explicada por cada término, sin la variabilidad entre réplicas.
# "Residuals" = interacción triple n × prevalencia × complejidad.
varianza_entre_escenarios <- function(df) {
  medias <- df[, .(ganancia = mean(ganancia)), by = .(n, prevalencia, complejidad)]
  a  <- anova(lm(ganancia ~ (factor(n) + factor(prevalencia) + factor(complejidad))^2,
                 data = medias))
  ss <- a[["Sum Sq"]]
  data.table::data.table(
    termino  = gsub("factor\\((\\w+)\\)", "\\1", trimws(rownames(a))),
    prop_var = ss / sum(ss))
}

tabla_var_escenarios <- function(gan) {
  t <- gan[!is.na(ganancia), varianza_entre_escenarios(.SD), by = .(comparacion, metrica)]
  data.table::fwrite(t, file.path(CONFIG$dir_tablas, "tabla_var_entre_escenarios.csv"))
  t
}

# ---- 5. Figuras --------------------------------------------------------------
NOMBRES_METRICAS <- c(auc = "AUC", pendiente_cal = "Pendiente de calibración",
                      citl = "Calibración global (CITL)", oe = "Razón O/E",
                      brier = "Brier", brier_escalado = "Brier escalado",
                      rmspe = "rMSPE vs riesgo verdadero",
                      mae = "MAE vs riesgo verdadero")
REFERENCIAS <- c(pendiente_cal = 1, citl = 0, oe = 1, rmspe = 0, mae = 0)
# Tema común para las figuras de la memoria: tamaño de letra legible al
# insertarlas a ancho de página (16 cm) y leyenda siempre visible abajo.

tema_comun <- list(
  theme_bw(base_size = 12) +
    theme(legend.position = "bottom",
          legend.title    = element_text(face = "bold"),
          strip.text      = element_text(size = 10)),
  scale_y_continuous(labels = scales::label_number(decimal.mark = ","))
)

ETIQUETAS_MODELO <- c(RL = "Regresión logística", RF = "Random Forest", XGB = "XGBoost")
COLORES_MODELO      <- c(RL = "#CC79A7", RF = "#E69F00", XGB = "#0072B2")
COLORES_COMPARACION <- c("RF vs RL" = "#E69F00", "XGB vs RL" = "#0072B2")
FORMAS_MODELO       <- c(RL = 16, RF = 17, XGB = 15)
partir_etiqueta  <- label_wrap_gen(width = 18)

# Fig. 1: distribución de cada métrica entre réplicas (una figura por métrica).
figura_distribuciones <- function(largo, metricas = c("auc", "pendiente_cal",
                                                      "brier_escalado", "rmspe")) {
  for (m in metricas) {
    d <- largo[metrica == m & !is.na(valor)]
    d[, n_prev := sprintf("n = %d\nprev. = %d %%", n, round(100 * prevalencia))]
    g <- ggplot(d, aes(x = modelo, y = valor, fill = modelo)) +
      geom_boxplot(outlier.size = 0.3, outlier.alpha = 0.3) +
      facet_grid(complejidad_txt ~ n_prev,
                 labeller = labeller(complejidad_txt = partir_etiqueta)) +
      scale_fill_manual(values = COLORES_MODELO, labels = ETIQUETAS_MODELO) +
      labs(x = NULL, y = NOMBRES_METRICAS[[m]], fill = "Modelo") +
      tema_comun
    if (m %in% names(REFERENCIAS)) {
      g <- g + geom_hline(yintercept = REFERENCIAS[[m]], linetype = "dashed")
    }
    ggsave(file.path(CONFIG$dir_figuras, paste0("fig_distribucion_", m, ".png")),
           g, width = 16, height = 18, units = "cm", dpi = 300)
  }
}

# Fig. 2: ganancia media frente a RL (± IC 95 % Monte Carlo) por escenario.
figura_ganancias <- function(ventaja, metricas = c("auc", "pendiente_cal",
                                                   "brier_escalado", "rmspe")) {
  d <- ventaja[metrica %in% metricas]
  d[, metrica_txt := factor(NOMBRES_METRICAS[as.character(metrica)],
                            levels = NOMBRES_METRICAS[metricas])]
  d[, escenario_txt := sprintf("n=%d · p=%d%%", n, round(100 * prevalencia))]
  g <- ggplot(d, aes(x = escenario_txt, y = ganancia_media, colour = comparacion)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_pointrange(aes(ymin = ic_inf, ymax = ic_sup),
                    position = position_dodge(width = 0.5), size = 0.3) +
    facet_grid(metrica_txt ~ complejidad_txt, scales = "free_y",
               labeller = partir_etiqueta) +
    labs(x = NULL, y = "Ganancia frente a RL (>0 = mejor que RL)",
         colour = "Comparación") +
    scale_colour_manual(values = COLORES_COMPARACION) +
    tema_comun +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  ggsave(file.path(CONFIG$dir_figuras, "fig_ganancia_vs_rl.png"),
         g, width = 16, height = 20, units = "cm", dpi = 300)
}

# Fig. 3: η² parcial de cada factor (OE4).
figura_eta2 <- function(eta, metricas = c("auc", "pendiente_cal",
                                          "brier_escalado", "rmspe")) {
  d <- eta[metrica %in% metricas]
  d[, metrica_txt := NOMBRES_METRICAS[as.character(metrica)]]
  g <- ggplot(d, aes(x = reorder(termino, eta2_parcial), y = eta2_parcial,
                     fill = comparacion)) +
    geom_col(position = "dodge") +
    coord_flip() +
    facet_wrap(~ metrica_txt) +
    labs(x = NULL, y = expression(eta^2 ~ "parcial"), fill = "Comparación") +
    scale_fill_manual(values = COLORES_COMPARACION) +
    tema_comun
  ggsave(file.path(CONFIG$dir_figuras, "fig_eta2_factores.png"),
         g, width = 16, height = 14, units = "cm", dpi = 300)
}

# ---- 6. Ejecución completa del análisis --------------------------------------
analizar <- function() {
  res     <- cargar_resultados()
  fallos  <- tabla_fallos(res)
  largo   <- pasar_a_largo(res)
  rend    <- tabla_rendimiento(largo)
  gan     <- ganancias_pareadas(largo)
  ventaja <- tabla_ventaja(gan)
  eta     <- tabla_eta2(gan)
  var_esc <- tabla_var_escenarios(gan)

  figura_distribuciones(largo)
  figura_ganancias(ventaja)
  figura_eta2(eta)

  message("Análisis terminado. Tablas en '", CONFIG$dir_tablas,
          "' y figuras en '", CONFIG$dir_figuras, "'.")
  invisible(list(resultados = res, fallos = fallos, rendimiento = rend,
                 ganancias = gan, ventaja = ventaja, eta2 = eta,
                 var_escenarios = var_esc))
}

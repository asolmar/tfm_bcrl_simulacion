# =============================================================================
# 03_metricas.R
# E y P de ADEMP: Estimands (estimandos) a nivel de réplica
# Corresponde al OE2 (discriminación, calibración y error de estimación).
# -----------------------------------------------------------------------------
# Cada modelo ajustado en una réplica se evalúa en el conjunto de validación
# independiente del escenario (n = 20.000), donde se conoce el riesgo
# verdadero de cada caso simulado. Métricas:
#
#  DISCRIMINACIÓN
#   auc            Área bajo la curva ROC (estadístico C).           Ideal: alto
#  CALIBRACIÓN
#   pendiente_cal  Pendiente de calibración: logit(Y) ~ logit(p).    Ideal: 1
#                  < 1 = predicciones demasiado extremas (sobreajuste).
#   citl           Calibración global (calibration-in-the-large):
#                  intercepto de logit(Y) ~ offset(logit(p)).         Ideal: 0
#   oe             Razón observados/esperados = mean(Y) / mean(p).   Ideal: 1
#  RENDIMIENTO GLOBAL
#   brier          Brier score = mean((p - Y)^2).                    Ideal: bajo
#   brier_escalado 1 - Brier / Brier del modelo nulo (prevalencia).  Ideal: alto
#  ERROR DE ESTIMACIÓN DEL RIESGO (solo posible en simulación)
#   rmspe          Raíz del error cuadrático medio frente al riesgo
#                  verdadero: sqrt(mean((p - p_verdadero)^2)).        Ideal: 0
#   mape           Error absoluto medio frente al riesgo verdadero.   Ideal: 0
#                  Equivale a un ICI calculado contra el riesgo verdadero.
# =============================================================================

# AUC por la fórmula de Mann-Whitney (rangos). Exacta y mucho más rápida que
# construir la curva ROC (importante: se calcula 36.000 veces).
auc_rapido <- function(y, p) {
  r  <- rank(p)
  n1 <- sum(y == 1)
  n0 <- length(y) - n1
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

calcular_metricas <- function(y, p, p_verdadero) {
  # Se acotan las probabilidades para evitar logit(0) o logit(1) = ±Inf
  # (RF puede devolver exactamente 0 o 1).
  p  <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  lp <- qlogis(p)

  pendiente <- suppressWarnings(coef(glm(y ~ lp, family = binomial()))[2])
  citl      <- suppressWarnings(coef(glm(y ~ 1 + offset(lp), family = binomial()))[1])

  brier      <- mean((p - y)^2)
  brier_nulo <- mean(y) * (1 - mean(y))

  c(auc            = auc_rapido(y, p),
    pendiente_cal  = unname(pendiente),
    citl           = unname(citl),
    oe             = mean(y) / mean(p),
    brier          = brier,
    brier_escalado = 1 - brier / brier_nulo,
    rmspe          = sqrt(mean((p - p_verdadero)^2)),
    mape           = mean(abs(p - p_verdadero)))
}

# Vector de NA con los mismos nombres (para réplicas en las que un modelo falla)
metricas_vacias <- function() setNames(rep(NA_real_, length(METRICAS)), METRICAS)

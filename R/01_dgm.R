# =============================================================================
# 01_dgm.R
# D de ADEMP: Data-generating mechanisms (mecanismos generadores de datos)
# Corresponde al OE1.
# -----------------------------------------------------------------------------
# Estructura en dos pasos:
#   Paso 1. Generar las variables predictoras (igual en los 12 escenarios), con
#           distribuciones y correlaciones clínicamente plausibles.
#   Paso 2. Generar el desenlace (BCRL sí/no) a partir de un predictor lineal
#           cuya FORMA depende del nivel de complejidad (1, 2 o 3), y cuyo
#           intercepto se calibra para fijar la prevalencia (20 % o 25 %).
#
# Los coeficientes se fijaron para que la discriminación máxima alcanzable
# (AUC del riesgo verdadero, "oráculo") sea similar en los tres niveles
# (~0,74-0,77; rango coherente con los modelos publicados, Shen et al. 2023).
# Así, las diferencias entre modelos se deben a la FORMA de la relación y no
# a que un nivel tenga más señal que otro. Esto se verifica en la tabla
# tablas/tabla_dgm_verificacion.csv que produce 04_simulacion.R.
# =============================================================================

# ---- Paso 1: predictoras ----------------------------------------------------
# Todas las variables se documentan con su supuesto. Supuestos = decisiones del
# investigador basadas en la literatura; deben recogerse en Materiales y métodos.
generar_predictores <- function(n) {

  # Edad (años). Normal(55, 11) truncada a [25, 90].
  edad <- pmin(pmax(rnorm(n, mean = 55, sd = 11), 25), 90)

  # IMC (kg/m²). Log-normal (asimetría a la derecha), media ~27, DE ~4,5,
  # ligera correlación positiva con la edad. Truncado a [16, 50].
  imc <- exp(rnorm(n, mean = log(26.5) + 0.004 * (edad - 55), sd = 0.16))
  imc <- pmin(pmax(imc, 16), 50)

  # Nº de ganglios extirpados en la linfadenectomía axilar.
  # 4 + Binomial negativa (media 10) -> media ~14, DE ~5.
  n_ganglios <- 4 + rnbinom(n, size = 6, mu = 10)

  # Nº de ganglios positivos: binomial sobre los extirpados con una fracción
  # de afectación individual ~ Beta(0,8; 3) (media ~21 %). Induce correlación
  # natural entre ganglios extirpados y positivos.
  frac_pos    <- rbeta(n, shape1 = 0.8, shape2 = 3)
  n_positivos <- rbinom(n, size = n_ganglios, prob = frac_pos)

  # Quimioterapia neoadyuvante (~31 %), más frecuente en pacientes jóvenes.
  qt_neoadyuvante <- rbinom(n, 1, plogis(-0.8 - 0.03 * (edad - 55)))

  # Quimioterapia con taxanos (~62 %), más frecuente en jóvenes y en
  # pacientes con neoadyuvancia.
  taxanos <- rbinom(n, 1, plogis(0.3 - 0.04 * (edad - 55) + 0.8 * qt_neoadyuvante))

  # Radioterapia sobre cadenas ganglionares regionales (~52 %): depende de la
  # carga ganglionar positiva y de la neoadyuvancia.
  rt_regional <- rbinom(n, 1, plogis(-1 + 0.35 * n_positivos + 0.5 * qt_neoadyuvante))

  # Comorbilidades: HTA (~29 %) y diabetes (~10 %), asociadas a edad e IMC.
  hta      <- rbinom(n, 1, plogis(-1.0 + 0.06 * (edad - 55) + 0.08 * (imc - 27)))
  diabetes <- rbinom(n, 1, plogis(-2.3 + 0.04 * (edad - 55) + 0.08 * (imc - 27)))

  # Seroma / complicación postoperatoria precoz (~20 %), asociada a IMC y a
  # la extensión de la disección axilar.
  seroma <- rbinom(n, 1, plogis(-1.4 + 0.04 * (imc - 27) + 0.03 * (n_ganglios - 14)))

  # Variables de ruido puro: no intervienen en el desenlace.
  ruido1 <- rnorm(n)
  ruido2 <- rnorm(n)

  data.frame(edad, imc, n_ganglios, n_positivos, qt_neoadyuvante, taxanos,
             rt_regional, hta, diabetes, seroma, ruido1, ruido2)
}

# ---- Paso 2a: predictor lineal según complejidad ----------------------------
# Devuelve el predictor lineal SIN intercepto (el intercepto se calibra aparte).
# Variables centradas en valores típicos (edad 55, IMC 27, 14 ganglios...)
# para que los coeficientes sean interpretables.
predictor_lineal <- function(d, complejidad) {

  # Parte común a los tres niveles (efectos lineales moderados).
  # Escala log-odds; exp(beta) = OR. Ej.: taxanos OR ≈ 1,57; seroma OR ≈ 1,65.
  lp_comun <- with(d,
      0.012 * (edad - 55) +
      0.05  * (n_positivos - 3) +
      0.40  * qt_neoadyuvante +
      0.45  * taxanos +
      0.30  * hta +
      0.25  * diabetes +
      0.50  * seroma)

  if (complejidad == 1) {
    # NIVEL 1 · Lineal-aditivo: la regresión logística está correctamente
    # especificada. IMC OR ≈ 1,12/kg·m²; ganglios OR ≈ 1,06/ganglio;
    # RT regional OR ≈ 2,5.
    return(lp_comun + with(d,
      0.11 * (imc - 27) +
      0.06 * (n_ganglios - 14) +
      0.90 * rt_regional))
  }

  # Componentes NO lineales + 1 interacción (niveles 2 y 3):
  #  - IMC con efecto umbral (solo a partir de obesidad, IMC > 30): "bisagra".
  #  - Ganglios extirpados con efecto en escalón suave alrededor de 17
  #    (función logística): poco riesgo añadido por debajo, salto por encima.
  #  - Interacción RT regional × nº de ganglios: la RT regional aumenta más el
  #    riesgo cuanto más extensa es la disección axilar.
  no_lineal <- with(d,
      0.20 * pmax(imc - 30, 0) +
      1.30 * plogis((n_ganglios - 17) / 1.2) +
      0.30 * rt_regional +
      0.09 * rt_regional * (n_ganglios - 14))

  if (complejidad == 2) {
    # NIVEL 2 · No lineal + 1 interacción
    return(lp_comun + no_lineal)
  }

  # NIVEL 3 · No lineal + varias interacciones (+ ruido latente, ver Paso 2b):
  #  - Efecto cuadrático (en U) de la edad.
  #  - Taxanos × obesidad.
  #  - QT neoadyuvante × RT regional.
  #  - HTA × edad < 50 (efecto de la HTA atenuado en jóvenes).
  lp_comun + no_lineal + with(d,
      0.003 * (edad - 55)^2 +
      0.90  * taxanos * (imc >= 30) +
      0.90  * qt_neoadyuvante * rt_regional -
      0.60  * hta * (edad < 50))
}

# ---- Paso 2b: riesgo verdadero ----------------------------------------------
# Niveles 1 y 2:  P(Y=1 | X) = expit(b0 + lp)
# Nivel 3:        Y depende además de un componente latente U ~ N(0, sigma²)
#                 NO observado:  P(Y=1 | X, U) = expit(b0 + lp + U).
#                 El riesgo verdadero relevante (lo máximo que puede estimar
#                 un modelo con las X observadas) es la integral sobre U:
#                 P(Y=1 | X) = E_U[ expit(b0 + lp + U) ],
#                 que se aproxima con una cuadratura de n_quad cuantiles de la
#                 normal (error de aproximación despreciable con 60 nodos).
riesgo_verdadero <- function(lp, b0, complejidad,
                             sigma = CONFIG$sigma_latente, K = CONFIG$n_quad) {
  if (complejidad < 3) return(plogis(b0 + lp))
  z <- qnorm((seq_len(K) - 0.5) / K)                 # nodos equiprobables
  rowMeans(plogis(outer(b0 + lp, sigma * z, "+")))   # media sobre U
}

# ---- Paso 2c: calibración del intercepto -----------------------------------
# Busca b0 tal que la prevalencia marginal E[P(Y=1|X)] en una superpoblación
# grande sea exactamente la prevalencia objetivo del escenario.
calibrar_intercepto <- function(superpoblacion, complejidad, prevalencia) {
  lp <- predictor_lineal(superpoblacion, complejidad)
  f  <- function(b0) mean(riesgo_verdadero(lp, b0, complejidad)) - prevalencia
  uniroot(f, interval = c(-15, 5), tol = 1e-8)$root
}

# ---- Generación de un conjunto de datos completo ---------------------------
# Devuelve las predictoras + riesgo_verdadero + desenlace observado (bclr).
# Nota: generar Y ~ Bernoulli(P(Y=1|X)) es equivalente a generar primero U y
# luego Y | X, U, porque solo observamos X e Y.
simular_datos <- function(n, complejidad, b0) {
  d  <- generar_predictores(n)
  lp <- predictor_lineal(d, complejidad)
  d$riesgo_verdadero <- riesgo_verdadero(lp, b0, complejidad)
  d$bclr <- rbinom(n, 1, d$riesgo_verdadero)
  d
}

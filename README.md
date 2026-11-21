# Comparación del rendimiento de modelos predictivos del riesgo de linfedema relacionado con cáncer de mama mediante un estudio de simulación bajo el marco ADEMP

TFM · Máster en Bioinformática y Bioestadística (UOC) · Alejandro Soler Martín

## Estructura

| Archivo | ADEMP | Contenido |
|---|---|---|
| `R/00_config.R` | — | Paquetes, parámetros, 12 escenarios (2 n × 2 prevalencias × 3 complejidades), predictores |
| `R/01_dgm.R` | D | Generación de predictores, predictor lineal por nivel de complejidad, riesgo verdadero, calibración del intercepto |
| `R/02_modelos.R` | M | RL, RF (ranger, ajuste por OOB) y XGBoost (CV 5 particiones + parada temprana) |
| `R/03_metricas.R` | E | AUC, pendiente de calibración, CITL, O/E, Brier, Brier escalado, rMSPE y MAE frente al riesgo verdadero |
| `R/04_simulacion.R` | — | Ejecución en paralelo, semillas por réplica, checkpoint por escenario, informe del piloto |
| `R/05_analisis.R` | P | Media, SE empírico, MCSE; ganancia pareada vs RL (OE3); η² parcial de los factores (OE4); figuras |
| `R/06_ilustracion.R` | — | Ilustración: coeficientes de la RL e importancia de variables en la réplica 1 de E12 (anexo) |
| `run_all.R` | — | Punto de entrada |

## Uso

1. Piloto: `modo_piloto = TRUE` en `R/00_config.R` → `source("run_all.R")`.
2. Revisar `tablas_piloto/tabla_dgm_verificacion.csv` y `tablas_piloto/piloto_nsim_necesario.csv`.
3. Completa: `modo_piloto = FALSE` → `source("run_all.R")`. Si se corta, relanzar: se reanuda.
4. `run_all.R` ejecuta también el análisis (tablas y figuras) y la ilustración. Si la simulación ya existe, los escenarios se omiten y solo se repite el análisis.

Reproducibilidad: semilla determinista `semilla_base + id_escenario·100000 + réplica`; `resultados/sessionInfo.txt` guarda versiones.

## Escenarios

El eje n usa los valores fijados en el protocolo: **270 y 440**. Como referencia, el n mínimo según los criterios de Riley et al. (BMJ 2020; 12 parámetros, C = 0,75, shrinkage 0,9) es 800 (prevalencia 20 %) y 686 (prevalencia 25 %); ambos niveles del diseño quedan por debajo de ese mínimo. Salida completa en `tablas/pmsampsize_salida.txt`.

| id | n | prevalencia | complejidad |
|---|---|---|---|
| 1–3 | 270 | 20 % | 1, 2, 3 |
| 4–6 | 270 | 25 % | 1, 2, 3 |
| 7–9 | 440 | 20 % | 1, 2, 3 |
| 10–12 | 440 | 25 % | 1, 2, 3 |

Complejidad: 1 = lineal-aditiva · 2 = no lineal + 1 interacción · 3 = no lineal + varias interacciones + componente latente no observado (σ = 1,5).


## Licencia

Código bajo licencia MIT (ver `LICENSE`).
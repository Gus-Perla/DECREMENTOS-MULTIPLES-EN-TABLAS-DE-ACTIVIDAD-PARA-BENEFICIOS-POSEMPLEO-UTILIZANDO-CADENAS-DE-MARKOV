# =====================================================================
#  00_configuracion.R
#  Tesis: Decrementos múltiples en tablas de actividad para beneficios
#         posempleo utilizando cadenas de Markov  (Avance 3)
#  Autor: Gustavo Perla  -  USFQ
#
#  Paquetes, rutas, constantes del modelo y funciones auxiliares que
#  usan todos los demás scripts.  El modelo se construye en la escala
#  de TIEMPO DE SERVICIO (antigüedad) t; la edad no interviene.
# =====================================================================

# ---- 1. Paquetes ----------------------------------------------------
paquetes <- c("dplyr", "tidyr", "mgcv", "survival", "deSolve",
              "expm", "ggplot2", "readr", "gridExtra")
faltan <- paquetes[!vapply(paquetes, requireNamespace, logical(1),
                           quietly = TRUE)]
if (length(faltan) > 0) install.packages(faltan)
# 'arrow' es opcional: solo se necesita para leer las bases en .parquet.
# Las bases también pueden estar en .csv o .csv.gz con el mismo nombre.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(mgcv); library(survival)
  library(deSolve); library(expm); library(ggplot2); library(readr)
})

# ---- 2. Rutas --------------------------------------------------------
# DIR_TESIS es la carpeta del proyecto (contiene R/, datos/ y salidas/).
if (!exists("DIR_TESIS")) DIR_TESIS <- getwd()
# Modo sintético: con Sys.setenv(TESIS_SINTETICO = "1") el flujo lee las
# bases simuladas de datos_sinteticos/ (ver R/generar_datos_sinteticos.R),
# escribe en salidas_sinteticas/ para no sobrescribir los resultados de la
# tesis y usa menos réplicas bootstrap.
MODO_SINTETICO <- identical(Sys.getenv("TESIS_SINTETICO"), "1")
if (MODO_SINTETICO) {
  DIR_DATOS  <- file.path(DIR_TESIS, "datos_sinteticos")
  DIR_SALIDA <- file.path(DIR_TESIS, "salidas_sinteticas")
  DIR_LATEX  <- file.path(DIR_SALIDA, "latex")
} else {
  DIR_DATOS  <- file.path(DIR_TESIS, "datos")
  DIR_SALIDA <- file.path(DIR_TESIS, "salidas")
  DIR_LATEX  <- file.path(DIR_TESIS, "latex")
}
DIR_FIG    <- file.path(DIR_SALIDA, "figuras")
dir.create(DIR_FIG, showWarnings = FALSE, recursive = TRUE)
dir.create(DIR_LATEX, showWarnings = FALSE, recursive = TRUE)

# Base de estimación (estudios actuariales 2018-2025, 500 empresas)
ARCHIVO_ESTIMACION <- file.path(DIR_DATOS,
  "estudios_actuariales_500_empresas_2018_2025.parquet")
# Base de validación (150 empresas nuevas, mismas columnas)
ARCHIVO_VALIDACION <- file.path(DIR_DATOS,
    "estudios_actuariales_150_nuevas_empresas_2018_2025.parquet")

# ---- 3. Constantes del modelo ---------------------------------------
# Espacio de estados S = {0: Activo, 1: Salida sin JP,
#                         2: Salida con JP, 3: Muerte}
ESTADOS <- c("Activo", "Salida sin JP", "Salida con JP", "Muerte")
TS_JP_PROPORCIONAL <- 20  # Código del Trabajo, art. 188 (despido, 20-25 años)
TS_JP_COMPLETA     <- 25  # Código del Trabajo, art. 216 (25 años o más)
UMBRALES <- c(TS_JP_PROPORCIONAL, TS_JP_COMPLETA)
TS_MAX   <- 40            # antigüedad máxima de la tabla
SEMILLA  <- 2026

# Rotación anual promedio usada por defecto en la práctica (comparador)
ROTACION_DEFECTO <- 0.118

# Códigos del campo 'tipo'
TIPOS_ACTIVO   <- c(-1, 2, 3, 4)  # activos (y traspaso entrante)
TIPOS_JUBILADO <- c(0, 1)         # jubilado pendiente / pensionista
TIPO_SALIDA_PREVIA <- 8           # salida de periodo anterior

# Escenario base del tratamiento temporal y de la clasificación:
#   w     : ubicación imputada del evento dentro de su ventana posible
#           (0.5 = hipótesis del año central)
#   u5    : antigüedad desde la que una salida tipo 5 (u 8) da derecho a JP
#   u7    : antigüedad desde la que un finiquito (tipo 7) da derecho a JP
#   desap : activos que desaparecen sin registro de salida: "excluir"
#           (censura al 1 de enero), "censura" (a mitad de año) o "salida"
#   brecha: incluir enlaces activo -> jubilado con más de un año de brecha
ESC_BASE <- list(nombre = "Base", w = 0.5, u5 = TS_JP_COMPLETA,
                 u7 = TS_JP_PROPORCIONAL, desap = "excluir", brecha = FALSE)

# Réplicas bootstrap
B_BOOTSTRAP <- 1000   # empresas de validación (modelo fijo)
B_TOTAL     <- 200    # con reajuste del modelo (incertidumbre total)
B_AJ        <- 200    # estimador de Aalen-Johansen
if (MODO_SINTETICO) {  # prueba rápida del flujo
  B_BOOTSTRAP <- 100; B_TOTAL <- 10; B_AJ <- 20
}

# ---- 4. Funciones auxiliares ----------------------------------------
# Bandas de antigüedad para los cuadros A/E
banda_ts <- function(t) cut(t, c(-Inf, 1, 2, 3, 5, 10, 15, 20, 25, Inf),
  labels = c("0-1", "1-2", "2-3", "3-5", "5-10", "10-15", "15-20",
             "20-25", "25+"), right = FALSE)

# Figuras en PDF con cairo (conserva tildes y eñes)
guardar_fig <- function(g, nombre, w = 7, h = 4.5) {
  disp <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
  ggsave(file.path(DIR_FIG, nombre), g, width = w, height = h, device = disp)
}

guardar_csv <- function(df, nombre) {
  readr::write_csv(df, file.path(DIR_SALIDA, nombre))
  invisible(df)
}

# Ruta de lectura: busca la base con el nombre indicado en .parquet (si
# 'arrow' está instalado), .csv.gz o .csv, en ese orden.
ruta_lectura <- function(ruta) {
  base <- sub("\\.(parquet|csv\\.gz|csv)$", "", ruta)
  cand <- paste0(base, c(".parquet", ".csv.gz", ".csv"))
  if (!requireNamespace("arrow", quietly = TRUE)) cand <- cand[-1]
  hay <- cand[file.exists(cand)]
  if (length(hay) == 0) {
    if (file.exists(paste0(base, ".parquet")))
      stop("La base está en .parquet: instale el paquete 'arrow'.")
    stop("No se encontró la base ", basename(base), " en ", dirname(base),
         ".\nVea la sección 'Datos' del README. Para probar el flujo sin los",
         " datos reales ejecute R/generar_datos_sinteticos.R y use",
         " Sys.setenv(TESIS_SINTETICO = \"1\").")
  }
  hay[1]
}

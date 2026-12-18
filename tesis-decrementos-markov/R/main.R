# =====================================================================
#  main.R  -  Ejecuta todo el flujo en orden.
#  Uso: abrir R en la carpeta del proyecto (la que contiene 'R/' y
#  'datos/') y ejecutar  source("R/main.R", encoding = "UTF-8").
#  Estructura esperada:
#     proyecto/
#       datos/estudios_actuariales_500_empresas_2018_2025.parquet
#       datos/estudios_actuariales_150_nuevas_empresas_2018_2025.parquet
#       R/00_configuracion.R ... R/10_figuras_adicionales.R
#  Los resultados quedan en proyecto/salidas/ y las tablas en latex/.
#  Tiempo aproximado: 40 minutos (la mayor parte, los bootstrap).
#  Prueba sin los datos reales: ejecutar antes
#     source("R/generar_datos_sinteticos.R"); Sys.setenv(TESIS_SINTETICO = "1")
#  y los resultados quedan en salidas_sinteticas/.
# =====================================================================
DIR_TESIS <- getwd()
pasos <- c("01_preparacion_datos",     # base persona-año, estados, exposición
           "02_ocurrencia_exposicion", # celdas de antigüedad: D_h y E_h
           "03_ajuste_gam",            # mu_{0,h}(t) por Poisson + GAM
           "04_kolmogorov_tabla",      # P_{0,h}(t), tabla Qx y tabla de actividad
           "05_aalen_johansen",        # contraste no paramétrico
           "06_sensibilidad",          # supuestos de tiempo y clasificación
           "07_ciiu",                  # tablas por sección y grupo CIIU
           "08_validacion",            # validación con las 150 empresas nuevas
           "09_tablas_latex",          # tablas para el documento
           "10_figuras_adicionales")   # cuasi-Poisson vs Poisson, CIIU S/J/D, tabla resumida
for (p in pasos) {
  cat("\n==========", p, "==========\n")
  source(file.path(DIR_TESIS, "R", paste0(p, ".R")), echo = FALSE, encoding = "UTF-8")
}
writeLines(capture.output(sessionInfo()), file.path(DIR_SALIDA, "sessionInfo.txt"))

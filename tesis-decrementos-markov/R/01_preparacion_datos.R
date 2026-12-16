# =====================================================================
#  01_preparacion_datos.R
#  Lee la base de estudios actuariales y construye la base persona-año
#  en riesgo (ver funciones_datos.R).  Toda la base se usa para estimar;
#  la validación se hace con la base independiente (script 08).
#  Salidas: salidas/base_riesgo.rds, 01_resumen_base.csv,
#           01_auditoria.csv, 01_enlaces.csv, 01_casos_ambiguos.csv,
#           01_conciliacion_exposicion.csv, 01_tasas_brutas_antiguedad.csv
# =====================================================================
source(file.path(DIR_TESIS, "R", "00_configuracion.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_datos.R"), encoding = "UTF-8")

bruto <- leer_base(ARCHIVO_ESTIMACION)
cat("Registros leídos:", nrow(bruto), "\n")

prep <- preparar_base(bruto, ESC_BASE)
base <- prep$base

resumen <- base %>%
  summarise(registros = n_distinct(id), exposicion = sum(E),
            salidas_sin_JP = sum(d1), salidas_con_JP = sum(d2),
            muertes = sum(d3), censuras = sum(censura),
            empresas = n_distinct(empresa_ruc),
            personas = n_distinct(paste(empresa_ruc, persona_id_anon))) %>%
  mutate(registros_leidos = nrow(bruto),
         ts_imputadas = prep$control$ts_imputadas,
         ingresos_excluidos = prep$control$ingresos_excluidos,
         salidas_ingresos_excluidos = prep$control$salidas_ingresos_excluidos,
         activos_desaparecidos = prep$control$activos_desaparecidos)
print(as.data.frame(resumen))
print(prep$control$auditoria)
guardar_csv(resumen, "01_resumen_base.csv")
guardar_csv(prep$control$auditoria, "01_auditoria.csv")
guardar_csv(prep$control$enlaces, "01_enlaces.csv")
guardar_csv(prep$control$ambiguos, "01_casos_ambiguos.csv")

# Conciliación de la exposición: total por registro, por causa (la
# muerte no tiene restricción de elegibilidad) y aporte de las censuras
concilia <- data.frame(
  concepto = c("Exposición total (años-persona)", "Exposición de la causa 3",
               "Aporte de las censuras", "Exposición de las celdas (script 02)"),
  valor = c(sum(base$E), sum(base$E3), sum(base$E[base$censura]), NA))
guardar_csv(concilia, "01_conciliacion_exposicion.csv")

# Tasas brutas m_{0h} = D_h / E_h por banda de antigüedad al 1 de enero.
# Las censuras aportan exposición y ningún evento.
tasas <- base %>%
  mutate(banda = banda_ts(t_ini)) %>%   # antigüedad al inicio del año
  group_by(banda) %>%
  summarise(E = sum(E), E1 = sum(E1), E2 = sum(E2), D1 = sum(d1), D2 = sum(d2), D3 = sum(d3),
            m01 = D1 / E1, m02 = ifelse(E2 > 0, D2 / E2, NA), m03 = D3 / E, .groups = "drop")
print(tasas)
guardar_csv(tasas, "01_tasas_brutas_antiguedad.csv")

# Rotación anual promedio observada (comparación con el valor por
# defecto de 11.8 %): q = 1 - exp(-D1/E1) con t < 25
rot <- base %>% summarise(D1 = sum(d1), E1 = sum(E1)) %>%
  mutate(m = D1 / E1, q = 1 - exp(-m))
guardar_csv(rot, "01_rotacion_promedio.csv")

saveRDS(base, file.path(DIR_SALIDA, "base_riesgo.rds"))
saveRDS(prep$control, file.path(DIR_SALIDA, "control_estimacion.rds"))

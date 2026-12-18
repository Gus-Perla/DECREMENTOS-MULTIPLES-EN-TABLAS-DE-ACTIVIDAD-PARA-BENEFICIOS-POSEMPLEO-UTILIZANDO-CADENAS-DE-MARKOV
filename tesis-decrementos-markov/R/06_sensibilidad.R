# =====================================================================
#  06_sensibilidad.R
#  Efecto de los supuestos de tratamiento temporal y de clasificación
#  sobre probabilidades relevantes (no solo sobre parámetros). Cada
#  escenario repite la construcción de la base y el ajuste completo:
#   - ubicación imputada del evento: w = 0.25 y w = 0.75 (base 0.5);
#   - activos que desaparecen sin registro: censura a mitad de año o
#     salida no registrada (base: censura al 1 de enero);
#   - salidas tipo 5 entre 20 y 25 años tratadas como despido (JP);
#   - finiquitos (tipo 7) entre 20 y 25 años sin derecho a JP;
#   - enlaces activo -> jubilado con brecha de más de un año incluidos.
#  También la sensibilidad del estimador de Aalen-Johansen a w.
#  Salidas: 06_sensibilidad.csv, 06_eventos_escenarios.csv, 06_aj_w.csv
# =====================================================================
source(file.path(DIR_TESIS, "R", "00_configuracion.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_datos.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_markov.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_modelo.R"), encoding = "UTF-8")
bruto <- leer_base(ARCHIVO_ESTIMACION)

ESCENARIOS <- list(
  ESC_BASE,
  modifyList(ESC_BASE, list(nombre = "Evento a 1/4 de la ventana (w = 0.25)", w = 0.25)),
  modifyList(ESC_BASE, list(nombre = "Evento a 3/4 de la ventana (w = 0.75)", w = 0.75)),
  modifyList(ESC_BASE, list(nombre = "Desaparecidos: censura a mitad de año", desap = "censura")),
  modifyList(ESC_BASE, list(nombre = "Desaparecidos: salida no registrada", desap = "salida")),
  modifyList(ESC_BASE, list(nombre = "Tipo 5 entre 20 y 25 años: despido (JP)", u5 = TS_JP_PROPORCIONAL)),
  modifyList(ESC_BASE, list(nombre = "Tipo 7 entre 20 y 25 años: sin JP", u7 = TS_JP_COMPLETA)),
  modifyList(ESC_BASE, list(nombre = "Enlaces con brecha incluidos", brecha = TRUE)))

indicadores <- function(fm) {
  P <- prob_cerrada(c(0, 1, 5, 20, 24.5, 25), 1, fm, n = 24)
  q <- tabla_qx(fm, raiz = 1)
  data.frame(P01_0 = P[1, "p01"], P01_1 = P[2, "p01"], P01_5 = P[3, "p01"],
             P02_20 = P[4, "p02"], P02_24.5 = P[5, "p02"], P02_25 = P[6, "p02"],
             P03_0 = P[1, "p03"], l20 = q$l_t[q$t == 20], l25 = q$l_t[q$t == 25],
             jp_carrera = sum(q$d2))
}

res <- lapply(ESCENARIOS, function(e) {
  cat("Escenario:", e$nombre, "\n")
  b <- preparar_base(bruto, e)$base
  m <- ajustar_gam(celdas_causa(b))
  list(ind = cbind(escenario = e$nombre, indicadores(function(t) intensidades(t, m))),
       ev = data.frame(escenario = e$nombre, sin_JP = sum(b$d1), con_JP = sum(b$d2),
                       muertes = sum(b$d3), censuras = sum(b$censura), exposicion = sum(b$E)),
       base = if (e$w != 0.5) b else NULL, w = e$w)
})
sens <- bind_rows(lapply(res, `[[`, "ind"))
print(sens, digits = 4)
guardar_csv(sens, "06_sensibilidad.csv")
guardar_csv(bind_rows(lapply(res, `[[`, "ev")), "06_eventos_escenarios.csv")

# ---- Aalen-Johansen con distintas ubicaciones del evento -----------------
source(file.path(DIR_TESIS, "R", "funciones_aj.R"), encoding = "UTF-8")
bases_w <- list("0.25" = res[[2]]$base, "0.5" = readRDS(file.path(DIR_SALIDA, "base_riesgo.rds")),
                "0.75" = res[[3]]$base)
aj_w <- bind_rows(lapply(names(bases_w), function(w) {
  d <- datos_aj(bases_w[[w]])
  bind_rows(aj_directo(d, 0, c(1, 2, 5)), aj_directo(d, 2, c(3, 4, 7)),
            aj_directo(d, 20, c(21, 25))) %>% mutate(w = as.numeric(w))
}))
print(aj_w, digits = 4)
guardar_csv(aj_w, "06_aj_w.csv")

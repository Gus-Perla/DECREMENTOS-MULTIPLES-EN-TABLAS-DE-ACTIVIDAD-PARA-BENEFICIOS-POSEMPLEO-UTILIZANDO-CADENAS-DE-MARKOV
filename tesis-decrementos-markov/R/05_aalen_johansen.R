# =====================================================================
#  05_aalen_johansen.R
#  Contraste no paramétrico de las intensidades graduadas.
#  En la escala de antigüedad t, con truncamiento a izquierda (cada
#  registro entra al riesgo en t_ini) y censura a derecha, se calcula el
#  estimador de Aalen-Johansen de P_{0,h}(s, t): la integral producto
#  del estimador de Nelson-Aalen de las intensidades acumuladas.
#  Usa los mismos datos y los mismos tiempos de evento imputados que el
#  modelo: es una comparación interna del ajuste, no una validación.
#  Se compara con P_{0,h}(s, t) del modelo graduado, y se acompaña de
#  intervalos bootstrap que remuestrean empresas.
#  Se reportan tres orígenes: s = 0 (desde el ingreso), s = 2 y s = 20
#  (desde el umbral de la JP proporcional).
#  Salidas: 05_aalen_johansen_vs_gam.csv, figuras.
# =====================================================================
source(file.path(DIR_TESIS, "R", "00_configuracion.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_markov.R"), encoding = "UTF-8")
base <- readRDS(file.path(DIR_SALIDA, "base_riesgo.rds"))
modelos <- readRDS(file.path(DIR_SALIDA, "modelos_gam.rds"))
intensidades <- readRDS(file.path(DIR_SALIDA, "funcion_intensidades.rds"))
fun_mu <- function(t) intensidades(t, modelos)

source(file.path(DIR_TESIS, "R", "funciones_aj.R"), encoding = "UTF-8")

datos <- datos_aj(base)
ORIG <- list(list(s = 0, h = c(1, 2, 3, 5, 10, 15, 20, 25, 30)),
             list(s = 2, h = c(1, 3, 8, 18)), list(s = 20, h = c(1, 2, 5, 10)))

comparar <- function(s, horizontes) {
  aj <- survfit(Surv(tstart, tstop, evento) ~ 1, data = datos, id = id,
                weights = peso, start.time = s)
  sm <- summary(aj, times = s + horizontes, extend = TRUE)
  col <- function(h) sm$pstate[, match(h, sm$states)]
  pd <- prob_desde(s, s + max(horizontes), fun_mu)
  mod <- as.matrix(pd[match(round(s + horizontes, 6), round(pd$t, 6)), c("p00", "p01", "p02", "p03")])
  list(tabla = data.frame(s = s, t = s + horizontes,
                          AJ_P01 = col("1"), Modelo_P01 = mod[, "p01"],
                          AJ_P02 = col("2"), Modelo_P02 = mod[, "p02"],
                          AJ_P03 = col("3"), Modelo_P03 = mod[, "p03"]),
       ajuste = aj)
}
cmp <- lapply(ORIG, function(o) comparar(o$s, o$h))
comp <- bind_rows(lapply(cmp, `[[`, "tabla"))

# verificación: cálculo directo = survfit
dir <- bind_rows(lapply(ORIG, function(o) aj_directo(datos, o$s, o$s + o$h)))
cat("Máx. |survfit - directo| =", max(abs(as.matrix(dir[, 3:5]) -
                                          as.matrix(comp[, c("AJ_P01", "AJ_P02", "AJ_P03")]))), "\n")

# ---- Bootstrap por empresa ---------------------------------------------
set.seed(SEMILLA)
id_emp <- split(seq_len(nrow(datos)), datos$empresa_ruc)
boot <- bind_rows(lapply(seq_len(B_AJ), function(b) {
  d <- datos[unlist(id_emp[sample(length(id_emp), replace = TRUE)], use.names = FALSE), ]
  bind_rows(lapply(ORIG, function(o) aj_directo(d, o$s, o$s + o$h)))
}))
ic <- boot %>% group_by(s, t) %>%
  summarise(P01_inf = quantile(P01, 0.025), P01_sup = quantile(P01, 0.975),
            P02_inf = quantile(P02, 0.025), P02_sup = quantile(P02, 0.975),
            P03_inf = quantile(P03, 0.025), P03_sup = quantile(P03, 0.975), .groups = "drop")
comp <- comp %>% left_join(ic, by = c("s", "t"))
print(comp, digits = 4)
guardar_csv(comp, "05_aalen_johansen_vs_gam.csv")

# ---- Figuras: P_{0,1}(0, t), P_{0,1}(2, t) y P_{0,2}(20, t) ----------------
curva <- function(c0, s0, h, hasta) {
  aj <- c0$ajuste
  fa <- data.frame(t = aj$time, P = aj$pstate[, match(h, aj$states)],
                   fuente = "Aalen-Johansen (tiempos imputados)") %>% filter(t <= hasta)
  pd <- prob_desde(s0, hasta, fun_mu)
  fm <- data.frame(t = pd$t, P = pd[[paste0("p0", h)]], fuente = "Modelo graduado (GAM + Kolmogorov)")
  bb <- boot %>% filter(s == s0) %>% group_by(t) %>%
    summarise(inf = quantile(.data[[paste0("P0", h)]], 0.025),
              sup = quantile(.data[[paste0("P0", h)]], 0.975), .groups = "drop")
  list(aj = fa, mod = fm, ic = bb)
}
dibujar <- function(cv, etiqueta, nombre) {
  g <- ggplot() +
    geom_errorbar(data = cv$ic, aes(t, ymin = inf, ymax = sup, colour = "IC 95 % bootstrap por empresa (AJ)"),
                  width = 0.3) +
    geom_step(data = cv$aj, aes(t, P, linetype = fuente)) +
    geom_line(data = cv$mod, aes(t, P, linetype = fuente)) +
    scale_colour_manual(NULL, values = "grey50") +
    labs(x = "Antigüedad t (años de servicio)", y = etiqueta, linetype = NULL) +
    theme_minimal() + theme(legend.position = "bottom", legend.box = "vertical")
  guardar_fig(g, nombre, w = 7, h = 4.6)
}
dibujar(curva(cmp[[1]], 0, "1", 30), "P[0,1](0, t): salida sin JP desde el ingreso", "aj_vs_gam_p01_s0.pdf")
dibujar(curva(cmp[[2]], 2, "1", 20), "P[0,1](2, t): salida sin JP desde t = 2", "aj_vs_gam_p01.pdf")
dibujar(curva(cmp[[3]], 20, "2", 30), "P[0,2](20, t): salida con JP desde t = 20", "aj_vs_gam_p02.pdf")

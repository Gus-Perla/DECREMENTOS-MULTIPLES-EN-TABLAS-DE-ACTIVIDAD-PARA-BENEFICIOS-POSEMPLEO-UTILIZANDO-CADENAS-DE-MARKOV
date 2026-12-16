# =====================================================================
#  09_tablas_latex.R
#  Escribe en latex/ las tablas del documento a partir de los resultados
#  de los scripts 01-08, para que los números del texto salgan siempre
#  de la última corrida.
# =====================================================================
source(file.path(DIR_TESIS, "R", "00_configuracion.R"), encoding = "UTF-8")
DIR_LATEX <- file.path(DIR_TESIS, "latex")
dir.create(DIR_LATEX, showWarnings = FALSE)
leer <- function(n) read_csv(file.path(DIR_SALIDA, n), show_col_types = FALSE)
fx <- function(v, d) ifelse(is.na(v), "--",
  gsub(" ", "\\\\,", formatC(v, format = "f", digits = d, big.mark = " ")))
fe <- function(v, d = 1) formatC(v, format = "e", digits = d)
ic <- function(a, b, d = 2) ifelse(is.na(a), "--", sprintf("[%s, %s]", fx(a, d), fx(b, d)))
escribir <- function(lineas, nombre) writeLines(lineas, file.path(DIR_LATEX, nombre))
tabular <- function(col, encabezado, filas)
  c(paste0("\\begin{tabular}{@{}", col, "@{}}"), "\\toprule",
    paste(encabezado, "\\\\ \\midrule"), paste0("{}", filas), "\\bottomrule", "\\end{tabular}")
NOM <- c(M = "Markov general", U = "Unidecremental", R = "Rotación 11.8\\,\\%",
         MS = "Markov por sección", MG = "Markov por grupo")

# ---- Resumen de la base ---------------------------------------------------
r <- leer("01_resumen_base.csv")
filas <- c(
  sprintf("Trabajadores-año activos al 1 de enero & %s \\\\", fx(r$registros, 0)),
  sprintf("Empresas / personas & %s / %s \\\\", fx(r$empresas, 0), fx(r$personas, 0)),
  sprintf("Exposición (años-persona) & %s \\\\", fx(r$exposicion, 1)),
  sprintf("Salidas sin JP ($0\\to1$) & %s \\\\", fx(r$salidas_sin_JP, 1)),
  sprintf("Salidas con JP ($0\\to2$) & %s \\\\", fx(r$salidas_con_JP, 1)),
  sprintf("Muertes ($0\\to3$) & %s \\\\", fx(r$muertes, 0)),
  sprintf("Censuras (traspaso saliente) & %s \\\\", fx(r$censuras, 0)))
escribir(tabular("lr", "Concepto & Base en riesgo", filas), "tabla_resumen.tex")

au <- leer("01_auditoria.csv")
escribir(tabular("lr", "Paso de depuración & Registros afectados", sprintf("%s & %s \\\\", au$paso, fx(au$registros, 0))),
         "tabla_auditoria.tex")
am <- leer("01_casos_ambiguos.csv")
escribir(tabular("lr", "Situación cuya causa no se observa & Registros", sprintf("%s & %s \\\\", am$caso, fx(am$registros, 0))),
         "tabla_ambiguos.tex")

# ---- Tasas brutas por banda de antigüedad ----------------------------------
tb <- leer("01_tasas_brutas_antiguedad.csv")
filas <- with(tb, sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
  banda, fx(E, 1), fx(D1, 0), fx(m01, 4), fx(E2, 1), fx(D2, 1), fx(m02, 4), fx(D3, 0), fx(m03, 5)))
escribir(tabular("lrrrrrrrr",
  "\\multicolumn{2}{c}{} & \\multicolumn{2}{c}{Salida sin JP} & \\multicolumn{3}{c}{Salida con JP} & \\multicolumn{2}{c}{Muerte} \\\\ \\cmidrule(lr){3-4}\\cmidrule(lr){5-7}\\cmidrule(l){8-9} Antigüedad $t$ & Exposición $E$ & $D_1$ & Tasa & $E_2$ & $D_2$ & Tasa & $D_3$ & Tasa", filas),
  "tabla_tasas_brutas.tex")

# ---- Diagnósticos de los GAM ------------------------------------------------
dg <- leer("03_diagnosticos_gam.csv")
filas <- with(dg, sprintf("%s & %s & %d & %d & %s & %s\\%% & %s & %s & %s \\\\",
  c("$0\\to1$ salida sin JP", "$0\\to2$ salida con JP", "$0\\to3$ muerte"),
  fx(eventos, 1), celdas, k, fx(edf, 2), fx(100 * dev_explicada, 1), fx(phi, 2), fx(k_indice, 2), fx(p_k, 2)))
escribir(tabular("lrrrrrrrr",
  "Causa & Eventos & Celdas & $k$ & gl efectivos & Dev.\\ explicada & $\\hat\\phi$ & Índice $k$ & $p$", filas),
  "tabla_gam.tex")
dk <- leer("03_diagnostico_k.csv")
escribir(tabular("lrrrrr", "Causa & $k$ & gl efectivos & $\\hat\\phi$ & Índice $k$ & $p$",
  with(dk, sprintf("%s & %d & %s & %s & %s & %s \\\\", causa, k, fx(edf, 2), fx(phi, 2), fx(k_indice, 2), fx(p_k, 3)))),
  "tabla_diag_k.tex")
qp <- leer("03_quasi_vs_poisson.csv")
escribir(tabular("lrrr", "Causa & gl cuasi-Poisson & gl Poisson & Dif.\\ relativa máx.",
  with(qp, sprintf("%s & %s & %s & %s\\%% \\\\", causa, fx(edf_quasi, 2), fx(edf_poisson, 2), fx(100 * dif_rel_max, 1)))),
  "tabla_quasi_poisson.tex")

# ---- Tabla anual de transiciones ------------------------------------------
tab <- leer("04_tabla_transiciones.csv")
filas <- with(tab, sprintf("%d & %s & %s & %s & %s & %s & %s & %s & %s\\%% \\\\",
  t, fx(p00, 5), fx(p01, 5), fx(p02, 5), fx(p03, 6), fx(q01_unidec, 5), fx(q03_unidec, 6),
  fx(1e5 * dif_abs_q3, 2), fx(100 * dif_rel_q3, 1)))
escribir(tabular("rrrrrrrrr",
  "$t$ & $P_{0,0}(t)$ & $P_{0,1}(t)$ & $P_{0,2}(t)$ & $P_{0,3}(t)$ & $q'_1(t)$ & $q'_3(t)$ & $\\Delta_3\\times10^5$ & $\\Delta_3$ rel.",
  filas), "tabla_transiciones.tex")

# ---- Verificaciones numéricas -----------------------------------------------
cv <- leer("04_convergencia_no_enteros.csv")
cvw <- cv %>% mutate(txt = sprintf("%s / %s", fe(err_con_corte), fe(err_sin_corte))) %>%
  select(n, s, txt) %>% pivot_wider(names_from = s, values_from = txt)
escribir(tabular("rccccc", paste("$n$ &", paste(sprintf("$s=%s$", names(cvw)[-1]), collapse = " & ")),
  apply(cvw, 1, function(x) paste0(paste(trimws(x), collapse = " & "), " \\\\"))),
  "tabla_convergencia.tex")

# ---- Tabla de actividad (decrementos múltiples) -----------------------------
act <- leer("04_tabla_actividad.csv")
sel <- act %>% filter(t %in% c(0:5, seq(10, 40, 5), 19:26)) %>% distinct(t, .keep_all = TRUE) %>% arrange(t)
filas <- with(sel, sprintf("%d & %s & %s & %s & %s \\\\",
  t, fx(l_t, 0), fx(d1, 0), fx(d2, 0), fx(d3, 1)))
escribir(tabular("rrrrr", "$t$ & $l_t$ & $d^{(1)}_t$ & $d^{(2)}_t$ & $d^{(3)}_t$", filas),
         "tabla_actividad.tex")

# ---- Aalen-Johansen vs. modelo ------------------------------------------------
aj <- leer("05_aalen_johansen_vs_gam.csv")
filas <- with(aj, sprintf("%g & %g & %s & %s & %s & %s & %s & %s \\\\", s, t,
  fx(AJ_P01, 4), ic(P01_inf, P01_sup, 3), fx(Modelo_P01, 4), fx(AJ_P02, 4), ic(P02_inf, P02_sup, 3),
  fx(Modelo_P02, 4)))
escribir(tabular("rrrcrrcr",
  "$s$ & $t$ & AJ $P_{0,1}$ & IC 95\\,\\% & Modelo & AJ $P_{0,2}$ & IC 95\\,\\% & Modelo", filas),
  "tabla_aj.tex")

# ---- Sensibilidad ---------------------------------------------------------------
se <- leer("06_sensibilidad.csv")
filas <- with(se, sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", escenario,
  fx(P01_0, 4), fx(P01_1, 4), fx(P02_20, 4), fx(P02_25, 4), fx(1e3 * P03_0, 3), fx(l20, 4), fx(l25, 4),
  fx(jp_carrera, 4)))
escribir(tabular("p{4.1cm}rrrrrrrr",
  "Escenario & $P_{0,1}(0)$ & $P_{0,1}(1)$ & $P_{0,2}(20)$ & $P_{0,2}(25)$ & $P_{0,3}(0)\\!\\times\\!10^3$ & $l_{20}/l_0$ & $l_{25}/l_0$ & JP carrera",
  filas), "tabla_sensibilidad.tex")
aw <- leer("06_aj_w.csv") %>% select(s, t, w, P01, P02) %>%
  pivot_wider(names_from = w, values_from = c(P01, P02))
filas <- apply(aw, 1, function(x) paste0(paste(c(x[1], x[2], fx(as.numeric(x[-(1:2)]), 4)), collapse = " & "), " \\\\"))
escribir(tabular("rrrrrrrr",
  "$s$ & $t$ & $P_{0,1}$, $w=0.25$ & $w=0.5$ & $w=0.75$ & $P_{0,2}$, $w=0.25$ & $w=0.5$ & $w=0.75$", filas),
  "tabla_aj_w.tex")

# ---- CIIU: modelos por sección y grupo ------------------------------------------
rm_ <- read_csv(file.path(DIR_SALIDA, "ciiu", "07_resumen_modelos.csv"), show_col_types = FALSE)
asig <- readRDS(file.path(DIR_SALIDA, "modelos_ciiu.rds"))$asignacion
rm_ <- rm_ %>% left_join(mutate(asig, grupo = as.character(grupo)) %>% select(seccion, grupo, AE1),
                         by = c("nombre" = "seccion"))
filas <- with(rm_, sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\",
  ifelse(tipo == "Sección", nombre, ifelse(tipo == "Grupo", nombre, "General")),
  ifelse(is.na(grupo), "--", sub("Rotación ", "", grupo)), fx(E, 0), fx(D1, 0), fx(D2, 0), fx(AE1, 2),
  fx(theta_JP, 2), fx(q1_0, 3), fx(q1_5, 3), fx(l20, 3), fx(jp_carrera, 3)))
escribir(tabular("llrrrrrrrrr",
  "Sección/grupo & Grupo & $E$ & $D_1$ & $D_2$ & A/E rot. & $\\hat\\theta_2$ & $q^{(1)}_0$ & $q^{(1)}_5$ & $l_{20}/l_0$ & JP carrera",
  filas), "tabla_ciiu_modelos.tex")

# ---- Tablas Qx (anexo) -----------------------------------------------------------
qg <- leer("04_tabla_qx_general.csv"); qu <- leer("04_tabla_qx_unidecremental.csv")
qr <- leer("04_tabla_qx_rotacion_11_8.csv")
filas <- sprintf("%d & %s & %s & %s & %s & %s & %s & %s & %s \\\\", qg$t, fx(qg$p_tau, 5), fx(qg$q1, 5),
                 fx(qg$q2, 5), fx(qg$q3, 6), fx(qu$q1, 5), fx(qu$q2, 5), fx(qu$q3, 6), fx(qr$q1, 3))
escribir(tabular("rrrrrrrrr",
  "$t$ & $p^{(\\tau)}_t$ & $q^{(1)}_t$ & $q^{(2)}_t$ & $q^{(3)}_t$ & $q'^{(1)}_t$ & $q'^{(2)}_t$ & $q'^{(3)}_t$ & $q^{(1)}_t$ fija",
  filas), "tabla_qx_general.tex")
for (v in c("q1", "q2")) {
  w <- read_csv(file.path(DIR_SALIDA, "ciiu", paste0("07_tabla_", v, "_por_ciiu.csv")), show_col_types = FALSE)
  if (v == "q1") w <- filter(w, t < 25) else w <- filter(w, t >= 19)
  cols <- setdiff(names(w), "t")
  filas <- apply(w, 1, function(x) paste0(paste(c(as.integer(x[1]), fx(as.numeric(x[-1]), 3)), collapse = " & "), " \\\\"))
  enc <- paste("$t$ &", paste(sub("Rotación ", "Rot.\\\\ ", cols), collapse = " & "))
  escribir(tabular(paste0("r", strrep("r", length(cols))), enc, filas), paste0("tabla_qx_ciiu_", v, ".tex"))
}

# ---- Validación ---------------------------------------------------------------
lv <- function(n) read_csv(file.path(DIR_SALIDA, "validacion", n), show_col_types = FALSE)
if (file.exists(file.path(DIR_SALIDA, "validacion", "08_razones_AE.csv"))) {
  au <- lv("08_auditoria.csv")
  escribir(tabular("lr", "Paso & Registros", sprintf("%s & %s \\\\", au$paso, fx(au$registros, 0))),
           "tabla_auditoria_val.tex")
  vz <- lv("08_validez.csv") %>% left_join(lv("08_puntajes.csv"), by = "metodo")
  escribir(tabular("lrrrrrr", "Método & Prob.\\ mínima & $\\max|\\sum_h\\hat P_h-1|$ & Negativas & $\\hat P=0$, $A>0$ & Brier & Log",
    with(vz, sprintf("%s & %s & %s & %d & %d & %s & %s \\\\", NOM[metodo], fx(min_prob, 5), fe(max_dif_suma),
                     negativas, eventos_prob_cero, fx(Brier, 5), fx(Log, 5)))), "tabla_puntajes.tex")
  df <- lv("08_diferencias_puntajes.csv")
  dt <- lv("08_ic_total_puntajes.csv")
  escribir(tabular("llrcr", "Comparación & Puntaje & Diferencia media & IC 95\\,\\% (pareado) & Réplicas $>0$",
    with(df, sprintf("%s & %s & %s & [%s, %s] & %s\\%% \\\\", comparacion, puntaje, fe(media, 2), fe(inf, 2),
                     fe(sup, 2), fx(100 * prop_positivas, 1)))), "tabla_dif_puntajes.tex")
  ae <- lv("08_razones_AE.csv"); it <- lv("08_ic_total_AE.csv")
  tot <- ae %>% filter(dimension == "total") %>% left_join(rename(it, inf_t = inf, sup_t = sup), by = c("metodo", "h"))
  filas <- with(tot %>% arrange(h, match(metodo, names(NOM))),
    sprintf("%s & %s & %s & %s & %s & %s & %s \\\\", ifelse(metodo == "M", ESTADOS[h + 1], ""), NOM[metodo],
            fx(o, 1), fx(e, 1), fx(AE, 3), ic(inf, sup, 3), ic(inf_t, sup_t, 3)))
  escribir(tabular("llrrrcc", "Estado & Método & $A$ & $E$ & A/E & IC val. & IC total", filas), "tabla_ae_total.tex")
  for (d in c("antiguedad", "edad", "anio", "ciiu")) {
    x <- ae %>% filter(dimension == d, metodo %in% c("M", "U", "R", "MS"))
    niv <- switch(d, antiguedad = levels(banda_ts(0)), edad = c("<25", "25-34", "35-44", "45-54", "55-64", "65+", "s/d"),
                  sort(unique(x$grupo)))
    filas <- sapply(niv[niv %in% x$grupo], function(g) {
      y <- filter(x, grupo == g)
      c1 <- filter(y, h == 1); c2 <- filter(y, h == 2); c3 <- filter(y, h == 3)
      f <- function(z, m) { v <- z[z$metodo == m, ]; if (!nrow(v) || is.na(v$AE)) "--" else fx(v$AE, 2) }
      sprintf("%s & %s & %s & %s & %s & %s & %s & %s & %s & %s & %s \\\\", g, fx(c1$n[1], 0),
              fx(c1$o[1], 0), f(c1, "M"), ic(c1$inf[c1$metodo == "M"], c1$sup[c1$metodo == "M"]), f(c1, "R"),
              if (d == "ciiu") f(c1, "MS") else f(c1, "U"),
              fx(c2$o[1], 0), f(c2, "M"), fx(c3$o[1], 0), f(c3, "M"))
    })
    enc <- sprintf("Grupo & $n$ & $A_1$ & A/E$_1$ M & IC 95\\,\\%% & A/E$_1$ R & A/E$_1$ %s & $A_2$ & A/E$_2$ M & $A_3$ & A/E$_3$ M",
                   if (d == "ciiu") "MS" else "U")
    escribir(tabular("lrrrcrrrrrr", enc, filas), paste0("tabla_ae_", d, ".tex"))
  }
  ch <- lv("08_chi_cuadrado.csv")
  escribir(tabular("llrrrrrrr", "Dimensión & Método & $X^2$ & Celdas & gl & $p$ ($\\chi^2$) & $p$ (sim.\\ indep.) & $p$ (sim.\\ empresa) & Ceros estr.",
    with(ch, sprintf("%s & %s & %s & %d & %d & %s & %s & %s & %d \\\\", dimension, NOM[metodo], fx(X2, 1), celdas, gl,
                     fe(p_chi2), fx(p_sim_indep, 3), fx(p_sim_empresa, 3), ceros_estructurales))), "tabla_chi2.tex")
  ci <- lv("08_ic_total_tabla.csv")
  q <- leer("04_tabla_qx_general.csv")
  filas <- c(sprintf("$q^{(1)}_0$ & %s & %s \\\\", fx(q$q1[1], 4), ic(ci$q1_0_inf, ci$q1_0_sup, 4)),
             sprintf("$q^{(1)}_1$ & %s & %s \\\\", fx(q$q1[2], 4), ic(ci$q1_1_inf, ci$q1_1_sup, 4)),
             sprintf("$q^{(2)}_{25}$ & %s & %s \\\\", fx(q$q2[26], 4), ic(ci$q2_25_inf, ci$q2_25_sup, 4)),
             sprintf("$q^{(3)}_0\\times10^3$ & %s & %s \\\\", fx(1e3 * q$q3[1], 3), ic(1e3 * ci$q3_0_inf, 1e3 * ci$q3_0_sup, 3)),
             sprintf("$l_{20}/l_0$ & %s & %s \\\\", fx(q$l_t[21] / 1e5, 4), ic(ci$l20_inf, ci$l20_sup, 4)),
             sprintf("$l_{25}/l_0$ & %s & %s \\\\", fx(q$l_t[26] / 1e5, 4), ic(ci$l25_inf, ci$l25_sup, 4)),
             sprintf("Salida con JP antes de 41 años & %s & %s \\\\", fx(sum(q$d2) / 1e5, 4), ic(ci$jp_carrera_inf, ci$jp_carrera_sup, 4)),
             sprintf("Muerte como activo antes de 41 años & %s & %s \\\\", fx(sum(q$d3) / 1e5, 4), ic(ci$muerte_carrera_inf, ci$muerte_carrera_sup, 4)))
  escribir(tabular("lrc", "Cantidad & Estimación & IC 95\\,\\%", filas), "tabla_ic_total.tex")
}
cat("Tablas LaTeX escritas en", DIR_LATEX, "\n")

# =====================================================================
#  10_figuras_adicionales.R
#  Resultados complementarios del documento:
#   (1) Comparación de las intensidades y probabilidades anuales
#       estimadas con cuasi-Poisson y con Poisson (mismo criterio REML).
#   (2) Rotación anual de las secciones CIIU S, J y D frente al modelo
#       general, con la exposición de cada sección por antigüedad.
#   (3) Tabla de transiciones resumida (mismas antigüedades que la
#       tabla de actividad); la tabla completa va al anexo.
#  Requiere las salidas de los scripts 02, 03, 04 y 07.
# =====================================================================
source(file.path(DIR_TESIS, "R", "00_configuracion.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_markov.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_modelo.R"), encoding = "UTF-8")
DIR_LATEX <- file.path(DIR_TESIS, "latex")
fx <- function(v, d) ifelse(is.na(v), "--",
  gsub(" ", "\\\\,", formatC(v, format = "f", digits = d, big.mark = " ")))
tabular <- function(col, encabezado, filas)
  c(paste0("\\begin{tabular}{@{}", col, "@{}}"), "\\toprule",
    paste(encabezado, "\\\\ \\midrule"), paste0(ifelse(startsWith(filas, "\\"), "", "{}"), filas),
    "\\bottomrule", "\\end{tabular}")
escribir <- function(lineas, nombre) writeLines(lineas, file.path(DIR_LATEX, nombre))

celdas  <- readRDS(file.path(DIR_SALIDA, "celdas.rds"))
modelos <- readRDS(file.path(DIR_SALIDA, "modelos_gam.rds"))

# ---- (1) Cuasi-Poisson frente a Poisson --------------------------------
pois <- ajustar_gam(celdas, escala = 1)        # phi fijo en 1: Poisson
mu_q <- function(t) intensidades(t, modelos)
mu_p <- function(t) intensidades(t, pois)

tt <- seq(0.25, 35, by = 0.05)
curvas <- bind_rows(
  data.frame(t = tt, causa = "Salida sin JP", Cuasi = mu_q(tt)[, 1], Poisson = mu_p(tt)[, 1]),
  data.frame(t = tt, causa = "Salida con JP", Cuasi = mu_q(tt)[, 2], Poisson = mu_p(tt)[, 2])) %>%
  filter(Cuasi > 0) %>%
  mutate(dif_rel = 100 * (Poisson / Cuasi - 1))
guardar_csv(curvas, "10_curvas_quasi_poisson.csv")

niveles <- c("Salida sin JP", "Salida con JP")
largo <- curvas %>% select(t, causa, Cuasi, Poisson) %>%
  pivot_longer(c(Cuasi, Poisson), names_to = "estimacion", values_to = "mu") %>%
  mutate(causa = factor(causa, niveles),
         estimacion = recode(estimacion, Cuasi = "Cuasi-Poisson", Poisson = "Poisson"))
g1 <- ggplot(largo, aes(t, mu, linetype = estimacion)) + geom_line() +
  facet_wrap(~ causa, scales = "free", nrow = 1) +
  scale_linetype_manual(NULL, values = c(1, 2)) +
  labs(x = NULL, y = expression(hat(mu)[list(0, h)](t))) +
  theme_minimal() + theme(legend.position = "top")
g2 <- ggplot(mutate(curvas, causa = factor(causa, niveles)), aes(t, dif_rel)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_line() +
  facet_wrap(~ causa, scales = "free_x", nrow = 1) +
  labs(x = "Antigüedad t (años de servicio)", y = "Poisson / cuasi-Poisson - 1 (%)") +
  theme_minimal() + theme(strip.text = element_blank())
fig <- gridExtra::arrangeGrob(g1, g2, ncol = 1, heights = c(1.15, 1))
guardar_fig(fig, "quasi_vs_poisson.pdf", w = 7, h = 5.2)

# Valores seleccionados: intensidades y probabilidades anuales
t_sel <- c(0.5, 1, 2, 5, 10, 15, 18, 20.5, 22, 24, 25.5, 28, 30, 33)
pq <- prob_cerrada(t_sel, 1, mu_q); pp <- prob_cerrada(t_sel, 1, mu_p)
mq <- mu_q(t_sel); mp <- mu_p(t_sel)
h_t <- ifelse(t_sel < 20, 1, 2)          # causa que se reporta en cada fila
tab_qp <- data.frame(t = t_sel, causa = ifelse(h_t == 1, "Salida sin JP", "Salida con JP"),
  mu_q = mq[cbind(seq_along(t_sel), ifelse(t_sel < 25, h_t, 2))],
  mu_p = mp[cbind(seq_along(t_sel), ifelse(t_sel < 25, h_t, 2))])
tab_qp$p_q <- ifelse(tab_qp$causa == "Salida sin JP", pq[, "p01"], pq[, "p02"])
tab_qp$p_p <- ifelse(tab_qp$causa == "Salida sin JP", pp[, "p01"], pp[, "p02"])
# entre 20 y 25 años conviven las dos salidas: se reportan ambas
extra <- t_sel >= 20 & t_sel < 25
tab_qp <- bind_rows(tab_qp,
  data.frame(t = t_sel[extra], causa = "Salida sin JP", mu_q = mq[extra, 1], mu_p = mp[extra, 1],
             p_q = pq[extra, "p01"], p_p = pp[extra, "p01"])) %>%
  mutate(dif = 100 * (mu_p / mu_q - 1)) %>% arrange(causa != "Salida sin JP", t)
guardar_csv(tab_qp, "10_tabla_quasi_poisson.csv")
filas <- with(tab_qp, sprintf("%s & %s & %s & %s & %s\\%% & %s & %s \\\\",
  causa, fx(t, 1), fx(mu_q, 4), fx(mu_p, 4),
  ifelse(dif < 0, paste0("$-$", fx(abs(dif), 1)), fx(dif, 1)), fx(p_q, 4), fx(p_p, 4)))
filas[duplicated(tab_qp$causa)] <- sub("^Salida (sin|con) JP", "", filas[duplicated(tab_qp$causa)])
k <- which(tab_qp$causa == "Salida con JP")[1]
filas <- append(filas, "\\midrule", after = k - 1)
escribir(tabular("lrrrrrr",
  "Causa & $t$ & $\\hat\\mu^{\\,\\mathrm{CP}}$ & $\\hat\\mu^{\\,\\mathrm{P}}$ & Dif. & $P^{\\mathrm{CP}}_{0,h}(t)$ & $P^{\\mathrm{P}}_{0,h}(t)$",
  filas), "tabla_quasi_poisson_valores.tex")

# ---- (2) Secciones S, J y D frente al modelo general --------------------
q1 <- read_csv(file.path(DIR_SALIDA, "ciiu", "07_tabla_q1_por_ciiu.csv"), show_col_types = FALSE)
sel <- c("General", "S", "J", "D")
etiq <- c(General = "Modelo general (todas las empresas)",
          S = "S: otras actividades de servicios", J = "J: información y comunicación",
          D = "D: suministro de electricidad y gas")
dq <- q1 %>% filter(t < 25) %>% select(t, all_of(sel)) %>%
  pivot_longer(-t, names_to = "seccion", values_to = "q1") %>%
  mutate(serie = factor(etiq[seccion], etiq))
g <- ggplot(dq, aes(t, q1, colour = serie, linetype = serie)) +
  annotate("rect", xmin = 14, xmax = 20, ymin = -Inf, ymax = Inf, alpha = 0.08) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.2) +
  scale_colour_manual(NULL, values = c("black", "#B03A2E", "#1F5FA8", "#1E7B4F")) +
  scale_linetype_manual(NULL, values = c(2, 1, 1, 1)) +
  scale_x_continuous(breaks = seq(0, 24, 2)) +
  labs(x = "Antigüedad t al inicio del año (años de servicio)",
       y = expression("Probabilidad anual de salida sin JP, " * q[t]^{(1)})) +
  theme_minimal() + theme(legend.position = "bottom") +
  guides(colour = guide_legend(ncol = 2), linetype = guide_legend(ncol = 2))
guardar_fig(g, "ciiu_secciones_SJD.pdf", w = 7, h = 4.8)

# Exposición y salidas sin JP por banda de antigüedad en S, J y D
base <- readRDS(file.path(DIR_SALIDA, "base_riesgo.rds"))
mods_ciiu <- readRDS(file.path(DIR_SALIDA, "modelos_ciiu.rds"))
expo <- base %>% filter(ciiu_seccion %in% c("S", "J", "D"), t_ini < 25) %>%
  mutate(banda = cut(t_ini, c(0, 5, 10, 14, 20, 25), right = FALSE,
                     labels = c("0-5", "5-10", "10-14", "14-20", "20-25"))) %>%
  group_by(ciiu_seccion, banda) %>%
  summarise(E1 = sum(E1), D1 = sum(d1), .groups = "drop") %>%
  mutate(tasa = D1 / E1)
soporte <- sapply(c("S", "J", "D"), function(s) mods_ciiu$secciones[[s]]$modelos$soporte[[1]])
print(expo, n = 30); print(soporte)
guardar_csv(expo, "10_exposicion_SJD.csv")
guardar_csv(data.frame(seccion = colnames(soporte), t_min = soporte[1, ], t_max = soporte[2, ]),
            "10_soporte_SJD.csv")

# ---- (3) Tabla de transiciones resumida -----------------------------------
tab <- read_csv(file.path(DIR_SALIDA, "04_tabla_transiciones.csv"), show_col_types = FALSE)
t_res <- sort(unique(c(0:5, seq(10, 40, 5), 19:26)))
filas <- with(filter(tab, t %in% t_res), sprintf("%d & %s & %s & %s & %s & %s & %s & %s & %s\\%% \\\\",
  t, fx(p00, 5), fx(p01, 5), fx(p02, 5), fx(p03, 6), fx(q01_unidec, 5), fx(q03_unidec, 6),
  fx(1e5 * dif_abs_q3, 2), fx(100 * dif_rel_q3, 1)))
escribir(tabular("rrrrrrrrr",
  "$t$ & $P_{0,0}(t)$ & $P_{0,1}(t)$ & $P_{0,2}(t)$ & $P_{0,3}(t)$ & $q'_1(t)$ & $q'_3(t)$ & $\\Delta_3\\times10^5$ & $\\Delta_3$ rel.",
  filas), "tabla_transiciones_resumen.tex")

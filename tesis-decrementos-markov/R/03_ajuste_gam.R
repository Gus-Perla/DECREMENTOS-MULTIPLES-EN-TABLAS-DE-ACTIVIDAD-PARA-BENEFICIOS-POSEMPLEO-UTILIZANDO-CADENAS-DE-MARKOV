# =====================================================================
#  03_ajuste_gam.R
#  Estimación y graduación de las intensidades por causa en función de
#  la antigüedad t:
#      mu_{0,h}(t),  h = 1 (salida sin JP), 2 (salida con JP), 3 (muerte)
#  La derivación es la verosimilitud de Poisson con offset ln(E):
#      E[D_{c,h}] = E_{c,h} * mu_{0,h}(t_{c,h}),   ln mu_{0,h}(t) = eta_h(t),
#  donde eta_h es un spline penalizado.  La estimación implementada es
#  cuasi-Poisson (Var[D] = phi E[D]): para un suavizado dado las
#  ecuaciones de estimación son las de Poisson, pero el suavizado se
#  elige por REML, que con familias quasi usa la cuasiverosimilitud
#  extendida; por eso la curva puede cambiar respecto de Poisson.
#  Salidas: salidas/modelos_gam.rds, salidas/funcion_intensidades.rds,
#           03_diagnosticos_gam.csv, 03_diagnostico_k.csv,
#           03_quasi_vs_poisson.csv, 03_heterogeneidad_empresas.csv, figuras.
# =====================================================================
source(file.path(DIR_TESIS, "R", "00_configuracion.R"), encoding = "UTF-8")
celdas <- readRDS(file.path(DIR_SALIDA, "celdas.rds"))
celdas_emp <- readRDS(file.path(DIR_SALIDA, "celdas_empresa.rds"))

source(file.path(DIR_TESIS, "R", "funciones_modelo.R"), encoding = "UTF-8")
# ajustar_gam() e intensidades(): ver funciones_modelo.R (rango k = 15, 8, 5)
modelos <- ajustar_gam(celdas)

# ---- Diagnósticos ----------------------------------------------------
diagnostico <- function(m, nombre) {
  kc <- k.check(m)
  data.frame(causa = nombre, eventos = sum(m$y), celdas = length(m$y),
             k = m$smooth[[1]]$bs.dim, edf = sum(m$edf) - 1,
             dev_explicada = summary(m)$dev.expl,
             phi = m$scale,                       # dispersión estimada
             k_indice = kc[1, "k-index"], p_k = kc[1, "p-value"],
             p_valor = summary(m)$s.table[1, "p-value"])
}
diag_gam <- bind_rows(diagnostico(modelos$m01, "0->1 salida sin JP"),
                      diagnostico(modelos$m02, "0->2 salida con JP"),
                      diagnostico(modelos$m03, "0->3 muerte"))
print(diag_gam, digits = 4)
guardar_csv(diag_gam, "03_diagnosticos_gam.csv")

# Diagnóstico de la dimensión de la base: con k insuficiente el índice
# k es menor que 1 y la falta de ajuste se confunde con sobredispersión
diag_k <- bind_rows(lapply(list(c(1, 10), c(1, 15), c(1, 20), c(2, 5), c(2, 8), c(3, 5)), function(v) {
  m <- gam(D ~ s(t, k = v[2]) + offset(log(E)), family = quasipoisson,
           data = filter(celdas, h == v[1]), method = "REML")
  kc <- k.check(m)
  data.frame(causa = ESTADOS[v[1] + 1], k = v[2], edf = sum(m$edf) - 1, phi = m$scale,
             k_indice = kc[1, "k-index"], p_k = kc[1, "p-value"])
}))
print(diag_k, digits = 3)
guardar_csv(diag_k, "03_diagnostico_k.csv")

# ---- Función de intensidades (la usan los scripts 04-08) --------------
saveRDS(modelos, file.path(DIR_SALIDA, "modelos_gam.rds"))
saveRDS(intensidades, file.path(DIR_SALIDA, "funcion_intensidades.rds"))
guardar_csv(data.frame(causa = ESTADOS[2:4], t_min = sapply(modelos$soporte, `[`, 1),
                       t_max = sapply(modelos$soporte, `[`, 2)), "03_soporte.csv")

# ---- Cuasi-Poisson frente a Poisson (mismo criterio REML) -------------
pois <- ajustar_gam(celdas, escala = 1)
tt <- seq(0.5, 35, by = 0.25)
mq <- intensidades(tt, modelos); mp <- intensidades(tt, pois)
comp <- data.frame(causa = ESTADOS[2:4],
                   edf_quasi = sapply(modelos[1:3], function(m) sum(m$edf) - 1),
                   edf_poisson = sapply(pois[1:3], function(m) sum(m$edf) - 1),
                   dif_rel_max = sapply(1:3, function(h) {
                     ok <- mq[, h] > 0; max(abs(mp[ok, h] / mq[ok, h] - 1)) }))
print(comp, digits = 3)
guardar_csv(comp, "03_quasi_vs_poisson.csv")

# ---- Heterogeneidad entre empresas -------------------------------------
# Mismo modelo de rotación con un efecto aleatorio gaussiano por empresa,
# ln mu = eta(t) + b_e.  Se compara la dispersión de Pearson con y sin el
# efecto para ver qué parte de la sobredispersión explica la empresa.
ce <- filter(celdas_emp, t < TS_JP_COMPLETA)
m01_re <- bam(D ~ s(t, k = K_GAM[1]) + s(emp, bs = "re") + offset(log(E)),
              family = poisson, data = ce, method = "fREML", discrete = TRUE)
m01_sin <- bam(D ~ s(t, k = K_GAM[1]) + offset(log(E)),
               family = poisson, data = ce, method = "fREML", discrete = TRUE)
disp <- function(m) sum(residuals(m, type = "pearson")^2) / m$df.residual
sd_emp <- as.numeric(gam.vcomp(m01_re)["s(emp)", "std.dev"])
het <- data.frame(sd_efecto_empresa = sd_emp, celdas = nrow(ce),
                  dispersion_sin_efecto = disp(m01_sin), dispersion_con_efecto = disp(m01_re))
print(het)
guardar_csv(het, "03_heterogeneidad_empresas.csv")

# ---- Tabla de intensidades graduadas con bandas del 95 % -------------
grilla <- data.frame(t = seq(0.125, TS_MAX, by = 0.125), E = 1)
banda <- function(m, nd, causa, h) {
  t0 <- nd$t
  nd$t <- pmin(pmax(nd$t, modelos$soporte[[h]][1]), modelos$soporte[[h]][2])
  p <- predict(m, nd, type = "link", se.fit = TRUE)
  data.frame(t = t0, causa = causa, mu = exp(p$fit),
             inf = exp(p$fit - 1.96 * p$se.fit), sup = exp(p$fit + 1.96 * p$se.fit))
}
curvas <- bind_rows(
  banda(modelos$m01, filter(grilla, t < TS_JP_COMPLETA), "Salida sin JP", 1),
  banda(modelos$m02, filter(grilla, t >= TS_JP_PROPORCIONAL), "Salida con JP", 2),
  banda(modelos$m03, grilla, "Muerte", 3))
guardar_csv(curvas, "03_intensidades_graduadas.csv")

brutas <- celdas %>%
  mutate(causa = ESTADOS[h + 1]) %>% filter(t <= TS_MAX, m > 0)
niveles <- c("Salida sin JP", "Salida con JP", "Muerte")
g <- ggplot(mutate(curvas, causa = factor(causa, niveles)), aes(t, mu)) +
  geom_ribbon(aes(ymin = inf, ymax = sup, fill = "Banda puntual del 95 %")) +
  geom_point(data = mutate(brutas, causa = factor(causa, niveles)),
             aes(t, m, size = E, shape = "Tasa bruta por celda"), colour = "grey40") +
  geom_line(aes(linetype = "Intensidad graduada")) +
  facet_wrap(~ causa, scales = "free_y", ncol = 1) +
  scale_fill_manual(NULL, values = "grey80") + scale_shape_manual(NULL, values = 1) +
  scale_linetype_manual(NULL, values = 1) +
  scale_size_area(max_size = 3, guide = "none") +
  labs(x = "Antigüedad t (años de servicio)", y = "Intensidad anual por causa") +
  theme_minimal() + theme(legend.position = "bottom")
guardar_fig(g, "intensidades_por_antiguedad.pdf", w = 7, h = 8)

# =====================================================================
#  funciones_modelo.R
#  Funciones de estimación que se reutilizan en los scripts 02 a 09:
#  celdas de ocurrencia-exposición, ajuste de los tres GAM e intensidades.
# =====================================================================

# Rango de las bases de los splines (elegido con k.check, script 03)
K_GAM <- c(15, 8, 5)

# Celdas de un cuarto de año de t_ini hasta 5 años de servicio (la
# rotación cambia rápido al inicio de la relación laboral) y de un año
# después.  Registros con más de 45 años de servicio quedan fuera.
corte_t <- function(t) ifelse(t < 5, floor(4 * t) / 4, floor(t))

# Ocurrencias D_{c,h}, exposiciones E_{c,h} y antigüedad media por celda y
# causa (opcionalmente por grupos: empresa, sección CIIU, ...)
celdas_causa <- function(b, grupos = character(0)) {
  b <- b %>% filter(t_ini < 45) %>% mutate(ct = corte_t(t_ini))
  bind_rows(lapply(1:3, function(h) {
    b %>% transmute(across(all_of(grupos)), ct, Eh = .data[[paste0("E", h)]],
                    th = .data[[paste0("t", h)]], dh = .data[[paste0("d", h)]]) %>%
      filter(Eh > 0 | dh > 0) %>%
      group_by(across(all_of(c(grupos, "ct")))) %>%
      summarise(t = weighted.mean(th, Eh), E = sum(Eh), D = sum(dh), N = n(),
                .groups = "drop") %>%
      filter(E > 0) %>% mutate(h = h, m = D / E)
  }))
}

# Ajuste de los tres GAM.  escala = 0: cuasi-Poisson (phi estimado);
# escala = 1: Poisson.  Devuelve también el soporte observado de cada
# causa (antigüedades representativas de celdas con >= 50 años-persona).
ajustar_gam <- function(celdas, escala = 0, k = K_GAM) {
  aj <- function(h) gam(D ~ s(t, k = k[h]) + offset(log(E)),
                        family = quasipoisson(link = "log"), scale = escala,
                        data = filter(celdas, h == !!h), method = "REML")
  m <- list(m01 = aj(1), m02 = aj(2), m03 = aj(3))
  m$soporte <- lapply(1:3, function(h) range(celdas$t[celdas$h == h & celdas$E >= 50]))
  m
}

# Intensidades mu_{0,1}, mu_{0,2}, mu_{0,3} en t (matriz n x 3).
# Restricciones legales: mu_{0,1} = 0 desde 25 años y mu_{0,2} = 0 antes
# de 20.  Fuera del soporte observado la intensidad se mantiene constante.
# 'factor' multiplica cada intensidad (modelos proporcionales por grupo).
intensidades <- function(t, mods = modelos) {
  pr <- function(m, h) {
    tt <- if (is.null(mods$soporte)) t else pmin(pmax(t, mods$soporte[[h]][1]), mods$soporte[[h]][2])
    as.numeric(predict(m, data.frame(t = tt, E = 1), type = "response"))
  }
  f <- if (is.null(mods$factor)) c(1, 1, 1) else mods$factor
  mu1 <- ifelse(t < TS_JP_COMPLETA, f[1] * pr(mods$m01, 1), 0)
  mu2 <- ifelse(t >= TS_JP_PROPORCIONAL, f[2] * pr(mods$m02, 2), 0)
  mu3 <- f[3] * pr(mods$m03, 3)
  cbind(mu01 = mu1, mu02 = mu2, mu03 = mu3)
}

# Probabilidades anuales para muchos registros: se calculan en una malla
# de antigüedades de paso 0.01 y se interpolan linealmente.
prob_malla <- function(t, fun_mu, metodo = prob_cerrada, paso = 0.01) {
  g <- seq(floor(min(t) / paso) * paso, ceiling(max(t) / paso) * paso + paso, by = paso)
  P <- metodo(g, 1, fun_mu, n = 12)
  sapply(colnames(P), function(cn) approx(g, P[, cn], xout = t)$y)
}

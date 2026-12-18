# =====================================================================
#  07_ciiu.R
#  Comparación por actividad económica (sección CIIU, primera letra del
#  código de la empresa).
#   (1) Separación: para cada sección con al menos 5 000 años-persona se
#       estima su propia tabla: la salida sin JP con un GAM propio (misma
#       especificación, rango 10); la salida con JP como un múltiplo de
#       la curva general, mu_{0,2,g}(t) = theta_g mu_{0,2}(t), porque los
#       eventos por sección son pocos; la muerte, con la curva general (88
#       muertes no permiten distinguir secciones). Las secciones pequeñas
#       se agrupan en "Otras".
#   (2) Patrones: con la razón A/E de la rotación de cada sección frente
#       al modelo general se forman tres grupos (rotación baja, media y
#       alta) y se estima una tabla por grupo con el mismo procedimiento.
#  Para cada sección y grupo se guarda la tabla Qx (t = 0, ..., 40).
#  Salidas: salidas/ciiu/*.csv, salidas/modelos_ciiu.rds, figuras.
# =====================================================================
source(file.path(DIR_TESIS, "R", "00_configuracion.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_markov.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_modelo.R"), encoding = "UTF-8")
DIR_CIIU <- file.path(DIR_SALIDA, "ciiu"); dir.create(DIR_CIIU, showWarnings = FALSE)
guardar_ciiu <- function(df, n) readr::write_csv(df, file.path(DIR_CIIU, n))

base <- readRDS(file.path(DIR_SALIDA, "base_riesgo.rds"))
modelos <- readRDS(file.path(DIR_SALIDA, "modelos_gam.rds"))
fun_mu <- function(t) intensidades(t, modelos)
E_MIN_SECCION <- 5000
CORTES_GRUPO <- c(0.85, 1.15)   # A/E de rotación: baja < 0.85 <= media <= 1.15 < alta

# ---- Secciones y esperados bajo el modelo general -----------------------
mu_reg <- fun_mu(pmin(base$t1, 44))   # intensidades en el punto medio de cada tramo
base <- base %>%
  mutate(e1 = E1 * mu_reg[, 1], e2 = E2 * intensidades(pmax(t2, 20), modelos)[, 2] * (E2 > 0),
         e3 = E3 * fun_mu(pmin(t3, 44))[, 3])
resumen_sec <- base %>% group_by(ciiu_seccion) %>%
  summarise(empresas = n_distinct(empresa_ruc), E = sum(E), D1 = sum(d1), D2 = sum(d2), D3 = sum(d3),
            e1 = sum(e1), e2 = sum(e2), e3 = sum(e3), .groups = "drop") %>%
  mutate(AE1 = D1 / e1, AE2 = D2 / e2, AE3 = D3 / e3,
         grupo_seccion = ifelse(E >= E_MIN_SECCION, ciiu_seccion, "Otras"))
secciones_pequenas <- resumen_sec$ciiu_seccion[resumen_sec$grupo_seccion == "Otras"]
base <- base %>% mutate(seccion = ifelse(ciiu_seccion %in% secciones_pequenas, "Otras", ciiu_seccion))

# ---- Ajuste de un grupo de empresas -------------------------------------
ajustar_grupo <- function(b) {
  ce <- celdas_causa(b)
  m01 <- gam(D ~ s(t, k = 10) + offset(log(E)), family = quasipoisson(link = "log"),
             data = filter(ce, h == 1), method = "REML")
  # salida con JP proporcional a la curva general: theta = D2 / esperado
  theta2 <- sum(b$d2) / sum(b$e2)
  m <- modelos
  m$m01 <- m01
  m$soporte[[1]] <- range(ce$t[ce$h == 1 & ce$E >= 50])
  m$factor <- c(1, theta2, 1)
  list(modelos = m, theta2 = theta2, edf1 = sum(m01$edf) - 1, phi1 = m01$scale,
       D1 = sum(b$d1), D2 = sum(b$d2), D3 = sum(b$d3), E = sum(b$E))
}

# ---- (1) Separación por sección -------------------------------------------
secciones <- sort(unique(base$seccion))
mod_sec <- lapply(setNames(secciones, secciones), function(s) ajustar_grupo(filter(base, seccion == s)))

# ---- (2) Patrones: grupos por nivel de rotación ---------------------------
ae_sec <- base %>% group_by(seccion) %>%
  summarise(D1 = sum(d1), e1 = sum(e1), .groups = "drop") %>% mutate(AE1 = D1 / e1) %>%
  mutate(grupo = cut(AE1, c(0, CORTES_GRUPO, Inf),
                     labels = c("Rotación baja", "Rotación media", "Rotación alta")))
base <- base %>% left_join(select(ae_sec, seccion, grupo), by = "seccion")
grupos <- levels(ae_sec$grupo)
mod_gru <- lapply(setNames(grupos, grupos), function(g) ajustar_grupo(filter(base, grupo == g)))

saveRDS(list(secciones = mod_sec, grupos = mod_gru, asignacion = ae_sec,
             pequenas = secciones_pequenas),
        file.path(DIR_SALIDA, "modelos_ciiu.rds"))

# ---- Resúmenes ------------------------------------------------------------
desc <- resumen_sec %>% left_join(select(ae_sec, seccion, grupo), by = c("grupo_seccion" = "seccion"))
guardar_ciiu(desc, "07_resumen_secciones.csv")
res_mod <- function(L, tipo) bind_rows(lapply(names(L), function(n) {
  x <- L[[n]]; q <- tabla_qx(function(t) intensidades(t, x$modelos), raiz = 1)
  data.frame(tipo = tipo, nombre = n, E = x$E, D1 = x$D1, D2 = x$D2, D3 = x$D3,
             edf_rotacion = x$edf1, phi_rotacion = x$phi1, theta_JP = x$theta2,
             q1_0 = q$q1[1], q1_1 = q$q1[2], q1_5 = q$q1[6], q2_25 = q$q2[26],
             l20 = q$l_t[21], l25 = q$l_t[26], jp_carrera = sum(q$d2))
}))
resumen_modelos <- bind_rows(res_mod(list(General = list(modelos = modelos, E = sum(base$E), D1 = sum(base$d1),
                                                          D2 = sum(base$d2), D3 = sum(base$d3),
                                                          edf1 = sum(modelos$m01$edf) - 1,
                                                          phi1 = modelos$m01$scale, theta2 = 1)), "General"),
                             res_mod(mod_sec, "Sección"), res_mod(mod_gru, "Grupo"))
print(resumen_modelos, digits = 3)
guardar_ciiu(resumen_modelos, "07_resumen_modelos.csv")

# ---- Tablas Qx ------------------------------------------------------------
qx_largo <- function(L, tipo) bind_rows(lapply(names(L), function(n)
  cbind(tipo = tipo, nombre = n, tabla_qx(function(t) intensidades(t, L[[n]]$modelos)))))
qx <- bind_rows(qx_largo(list(General = list(modelos = modelos)), "General"),
                qx_largo(mod_sec, "Sección"), qx_largo(mod_gru, "Grupo"))
guardar_ciiu(qx, "07_tablas_qx_ciiu_largo.csv")
for (v in c("q1", "q2", "q3", "p_tau")) {
  w <- qx %>% select(tipo, nombre, t, all_of(v)) %>%
    mutate(col = ifelse(tipo == "General", "General", nombre)) %>%
    select(-tipo, -nombre) %>% pivot_wider(names_from = col, values_from = all_of(v))
  guardar_ciiu(w, paste0("07_tabla_", v, "_por_ciiu.csv"))
}

# ---- Figura: rotación anual por sección y por grupo ------------------------
g <- qx %>% filter(tipo != "General", t <= 24) %>%
  ggplot(aes(t, q1, group = nombre)) +
  geom_line(data = ~ filter(.x, tipo == "Sección"), colour = "grey60") +
  geom_line(data = ~ filter(.x, tipo == "Grupo"), aes(linetype = nombre), linewidth = 0.8) +
  geom_line(data = filter(qx, tipo == "General", t <= 24), aes(colour = "General"), linewidth = 0.8) +
  scale_colour_manual(NULL, values = "#B2182B") +
  labs(x = "Antigüedad t al inicio del año (años de servicio)",
       y = expression(q[t]^{(1)} ~ ": salida sin JP"), linetype = "Grupo CIIU") +
  theme_minimal() + theme(legend.position = "bottom")
guardar_fig(g, "ciiu_rotacion.pdf", w = 7, h = 4.5)

# ---- Figuras por grupo: secciones del grupo, curva del grupo y general ------
for (g in grupos) {
  secs <- as.character(ae_sec$seccion[ae_sec$grupo == g])
  d <- qx %>%
    filter((tipo == "Sección" & nombre %in% secs) | (tipo == "Grupo" & nombre == g) | tipo == "General") %>%
    mutate(curva = case_when(tipo == "Sección" ~ paste("Sección", nombre),
                             tipo == "Grupo" ~ paste("Grupo:", g), TRUE ~ "Modelo general")) %>%
    select(curva, tipo, t, q1, q2) %>%
    pivot_longer(c(q1, q2), names_to = "causa", values_to = "q") %>%
    filter((causa == "q1" & t < TS_JP_COMPLETA) | (causa == "q2" & t >= 19)) %>%
    mutate(causa = factor(recode(causa, q1 = "Salida sin JP: q(1)_t", q2 = "Salida con JP: q(2)_t"),
                          levels = c("Salida sin JP: q(1)_t", "Salida con JP: q(2)_t")))
  g_fig <- ggplot(d, aes(t, q, colour = curva, linetype = tipo, linewidth = tipo)) +
    geom_line() +
    facet_wrap(~ causa, scales = "free") +
    scale_linetype_manual(values = c(General = 2, Grupo = 1, "Sección" = 1), guide = "none") +
    scale_linewidth_manual(values = c(General = 0.7, Grupo = 1.1, "Sección" = 0.45), guide = "none") +
    labs(x = "Antigüedad t al inicio del año (años de servicio)", y = "Probabilidad anual", colour = NULL,
         title = g) +
    theme_minimal() + theme(legend.position = "bottom")
  guardar_fig(g_fig, paste0("ciiu_grupo_", sub("Rotación ", "", g), ".pdf"), w = 8, h = 4.6)
}

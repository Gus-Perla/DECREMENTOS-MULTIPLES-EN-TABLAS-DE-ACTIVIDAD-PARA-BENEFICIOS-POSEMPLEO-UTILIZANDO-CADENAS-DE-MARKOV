# =====================================================================
#  08_validacion.R
#  VALIDACIÓN FUERA DE MUESTRA con la base independiente de empresas
#  'estudios_actuariales_150_nuevas_empresas_2018_2025' (mismas columnas
#  que la base de estimación), procesada con exactamente las mismas
#  reglas (funciones_datos.R).  Ningún parámetro se reestima con ella.
#
#  Para cada trabajador activo al 1 de enero se comparan los movimientos
#  observados al 31 de diciembre (permanece, sale sin JP, sale con JP,
#  muere) con los esperados bajo:
#    M  : modelo de Markov de decrementos múltiples, mu_{0,h}(t);
#    U  : enfoque unidecremental tradicional con las mismas intensidades,
#         q'_h = 1 - exp(-int mu_{0,h}),  permanece = 1 - sum_h q'_h;
#    R  : rotación fija de 11.8 % (valor por defecto) para la salida sin
#         JP, y salida con JP y muerte unidecrementales;
#    MS : Markov con la tabla de la sección CIIU de la empresa;
#    MG : Markov con la tabla del grupo CIIU (rotación baja/media/alta).
#  Medidas: razones A/E por causa, banda de antigüedad, año, edad y
#  sección CIIU; prueba de Pearson con celdas clasificadas y referencia
#  simulada; puntajes de Brier y logarítmico; bootstrap por empresa con
#  el modelo fijo y bootstrap con reajuste del modelo (incertidumbre total).
#  Salidas: salidas/validacion/*.csv, figuras.
# =====================================================================
source(file.path(DIR_TESIS, "R", "00_configuracion.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_datos.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_markov.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_modelo.R"), encoding = "UTF-8")

DIR_VAL <- file.path(DIR_SALIDA, "validacion")
dir.create(DIR_VAL, showWarnings = FALSE, recursive = TRUE)
guardar_val <- function(df, nombre) readr::write_csv(df, file.path(DIR_VAL, nombre))

modelos <- readRDS(file.path(DIR_SALIDA, "modelos_gam.rds"))
fun_mu <- function(t) intensidades(t, modelos)
ciiu <- readRDS(file.path(DIR_SALIDA, "modelos_ciiu.rds"))
het <- read_csv(file.path(DIR_SALIDA, "03_heterogeneidad_empresas.csv"), show_col_types = FALSE)

# ---- 1. Base de validación con las mismas reglas -----------------------
bruto_val <- leer_base(ARCHIVO_VALIDACION)
base_est <- readRDS(file.path(DIR_SALIDA, "base_riesgo.rds"))
comunes <- intersect(unique(bruto_val$empresa_ruc), unique(base_est$empresa_ruc))
cat("Empresas en común con la base de estimación (excluidas):", length(comunes), "\n")
indep <- data.frame(empresas_validacion = n_distinct(bruto_val$empresa_ruc),
                    empresas_comunes = length(comunes),
                    registros_comunes = sum(bruto_val$empresa_ruc %in% comunes))
bruto_val <- bruto_val %>% filter(!empresa_ruc %in% comunes)
prep <- preparar_base(bruto_val, ESC_BASE)
guardar_val(indep, "08_independencia.csv")
guardar_val(prep$control$auditoria, "08_auditoria.csv")
guardar_val(prep$base %>% summarise(registros = n_distinct(id), exposicion = sum(E), sin_JP = sum(d1),
                                    con_JP = sum(d2), muertes = sum(d3), censuras = sum(censura),
                                    empresas = n_distinct(empresa_ruc)), "08_resumen.csv")
val <- resultado_registro(prep$base)        # sin censuras (destino desconocido)
cat("Registros de validación:", nrow(val), " | empresas:", n_distinct(val$empresa_ruc), "\n")
obs <- as.matrix(val[, c("o0", "o1", "o2", "o3")])

# ---- 2. Probabilidades esperadas por registro --------------------------
P_M <- prob_malla(val$t_ini, fun_mu)
P_U <- prob_malla(val$t_ini, fun_mu, prob_unidecremental)
P_R <- prob_malla(val$t_ini, fun_mu, prob_rotacion_fija)
por_grupo <- function(clave, lista) {
  P <- matrix(NA_real_, nrow(val), 4, dimnames = list(NULL, colnames(P_M)))
  for (g in unique(clave)) {
    i <- which(clave == g)
    fm <- if (g %in% names(lista)) function(t) intensidades(t, lista[[g]]$modelos) else fun_mu
    P[i, ] <- prob_malla(val$t_ini[i], fm)
  }
  P
}
val <- val %>%
  mutate(seccion = ifelse(ciiu_seccion %in% ciiu$pequenas | !ciiu_seccion %in% names(ciiu$secciones),
                          "Otras", ciiu_seccion)) %>%
  left_join(select(ciiu$asignacion, seccion, grupo), by = "seccion") %>%
  mutate(grupo = as.character(grupo))
P_MS <- por_grupo(val$seccion, ciiu$secciones)
P_MG <- por_grupo(val$grupo, ciiu$grupos)
metodos <- list(M = P_M, U = P_U, R = P_R, MS = P_MS, MG = P_MG)
NOMBRES <- c(M = "Markov general", U = "Unidecremental", R = "Rotación 11.8 %",
             MS = "Markov por sección CIIU", MG = "Markov por grupo CIIU")

# Validez: todas las predicciones deben ser distribuciones de probabilidad
validez <- bind_rows(lapply(names(metodos), function(mt) {
  P <- metodos[[mt]]
  data.frame(metodo = mt, min_prob = min(P), max_dif_suma = max(abs(rowSums(P) - 1)),
             negativas = sum(P < 0), eventos_prob_cero = sum(obs > 0 & P <= 0))
}))
print(validez)
guardar_val(validez, "08_validez.csv")

# ---- 3. Razones A/E ------------------------------------------------------
tabla_AE <- function(agrupador, dimension, idx = seq_len(nrow(val))) {
  lapply(names(metodos), function(mt) {
    P <- metodos[[mt]][idx, , drop = FALSE]; O <- obs[idx, , drop = FALSE]
    data.frame(grupo = agrupador[idx], o0 = O[, 1], o1 = O[, 2], o2 = O[, 3],
               o3 = O[, 4], e0 = P[, 1], e1 = P[, 2], e2 = P[, 3], e3 = P[, 4]) %>%
      group_by(grupo) %>%
      summarise(n = n(), across(o0:e3, sum), .groups = "drop") %>%
      mutate(metodo = mt, dimension = dimension)
  }) %>% bind_rows() %>%
    mutate(AE_permanece = o0 / e0, AE_sin_JP = o1 / e1,
           AE_con_JP = ifelse(e2 > 0, o2 / e2, NA), AE_muerte = o3 / e3)
}
banda_edad <- as.character(cut(val$edad, c(-Inf, 25, 35, 45, 55, 65, Inf), right = FALSE,
                               labels = c("<25", "25-34", "35-44", "45-54", "55-64", "65+")))
banda_edad[is.na(banda_edad)] <- "s/d"
DIM <- list(total = rep("Total", nrow(val)), antiguedad = as.character(banda_ts(val$t_ini)),
            anio = as.character(val$anio), edad = banda_edad, ciiu = val$seccion)
ae <- bind_rows(lapply(names(DIM), function(d) tabla_AE(DIM[[d]], d)))

# ---- 4. Bootstrap por empresa (modelo fijo) ------------------------------
# Se remuestrean empresas de validación con reemplazo (respeta la
# dependencia entre trabajadores de una misma empresa); los intervalos
# reflejan la variación de la muestra de validación.
set.seed(SEMILLA)
emp <- sort(unique(val$empresa_ruc)); ie <- match(val$empresa_ruc, emp)
W <- sapply(seq_len(B_BOOTSTRAP), function(b) tabulate(sample(length(emp), replace = TRUE), length(emp)))
suma_emp <- function(v) as.numeric(rowsum(v, ie, reorder = TRUE))
ic_ae <- bind_rows(lapply(names(DIM), function(d) {
  g <- DIM[[d]]
  bind_rows(lapply(unique(g), function(gr) {
    sel <- g == gr
    bind_rows(lapply(names(metodos), function(mt) {
      bind_rows(lapply(0:3, function(h) {
        A <- suma_emp(obs[, h + 1] * sel) %*% W; E <- suma_emp(metodos[[mt]][, h + 1] * sel) %*% W
        r <- ifelse(E > 0, A / E, NA)
        data.frame(dimension = d, grupo = gr, metodo = mt, h = h,
                   inf = quantile(r, 0.025, na.rm = TRUE), sup = quantile(r, 0.975, na.rm = TRUE))
      }))
    }))
  }))
}))
ae_largo <- ae %>% select(dimension, grupo, metodo, n, starts_with("o"), starts_with("e")) %>%
  pivot_longer(c(o0:o3, e0:e3), names_to = c(".value", "h"), names_pattern = "(.)(.)") %>%
  mutate(h = as.integer(h), AE = ifelse(e > 0, o / e, NA)) %>%
  left_join(ic_ae, by = c("dimension", "grupo", "metodo", "h"))
guardar_val(ae_largo, "08_razones_AE.csv")
print(as.data.frame(filter(ae_largo, dimension == "total")), digits = 4)

# ---- 5. Prueba global de Pearson -----------------------------------------
# Celdas clasificadas: ceros estructurales (esperado nulo por la regla
# legal y sin eventos) se omiten; eventos con esperado nulo se cuentan
# aparte; celdas con esperado < 5 se agrupan con bandas contiguas.
# La referencia chi-cuadrado con 'celdas - bandas' gl se informa solo
# como referencia: los trabajadores de una empresa no son independientes.
# La distribución de X^2 se simula bajo el modelo, con trabajadores
# independientes y con un efecto multiplicativo de empresa en la
# rotación (desviación estándar estimada en el script 03).
agrupar <- function(A, E, e_min = 5) {
  grp <- integer(length(E)); g <- 1L; acc <- 0
  for (i in seq_along(E)) { grp[i] <- g; acc <- acc + E[i]; if (acc >= e_min) { g <- g + 1L; acc <- 0 } }
  if (acc < e_min && g > 1L) grp[grp == g] <- g - 1L
  list(A = tapply(A, grp, sum), E = tapply(E, grp, sum))
}
X2 <- function(A, E) {   # matrices banda x estado
  s <- 0; celdas <- 0; ceros <- 0; pcero <- 0
  for (h in 1:4) {
    ceros <- ceros + sum(E[, h] <= 0 & A[, h] <= 0); pcero <- pcero + sum(E[, h] <= 0 & A[, h] > 0)
    ok <- E[, h] > 0; if (!any(ok)) next
    a <- agrupar(A[ok, h], E[ok, h]); s <- s + sum((a$A - a$E)^2 / a$E); celdas <- celdas + length(a$E)
  }
  c(X2 = s, celdas = celdas, ceros = ceros, prob_cero = pcero)
}
sd_emp <- het$sd_efecto_empresa
simular <- function(P, g, sigma, R = 300) {
  E <- rowsum(P, g)
  sapply(seq_len(R), function(r) {
    Pr <- P
    if (sigma > 0) {
      z <- exp(rnorm(length(emp), -sigma^2 / 2, sigma))[ie]
      Pr[, 2] <- pmin(P[, 2] * z, 1 - rowSums(P[, 3:4]))
      Pr[, 1] <- 1 - rowSums(Pr[, 2:4])
    }
    u <- runif(nrow(P)); cs <- cbind(Pr[, 1], Pr[, 1] + Pr[, 2], Pr[, 1] + Pr[, 2] + Pr[, 3])
    y <- 1L + rowSums(u > cs)
    Y <- matrix(0, nrow(P), 4); Y[cbind(seq_len(nrow(P)), y)] <- 1
    X2(rowsum(Y, g), E)["X2"]
  })
}
set.seed(SEMILLA)
pruebas <- bind_rows(lapply(c("antiguedad", "anio", "edad", "ciiu"), function(d) {
  g <- DIM[[d]]
  bind_rows(lapply(names(metodos), function(mt) {
    P <- metodos[[mt]]; x <- X2(rowsum(obs, g), rowsum(P, g))
    nb <- length(unique(g)); gl <- x["celdas"] - nb
    s0 <- simular(P, g, 0); s1 <- simular(P, g, sd_emp)
    data.frame(dimension = d, metodo = mt, X2 = x["X2"], celdas = x["celdas"], gl = gl,
               p_chi2 = pchisq(x["X2"], gl, lower.tail = FALSE),
               p_sim_indep = mean(s0 >= x["X2"]), p_sim_empresa = mean(s1 >= x["X2"]),
               ceros_estructurales = x["ceros"], eventos_prob_cero = x["prob_cero"])
  }))
}))
print(as.data.frame(pruebas), digits = 4)
guardar_val(pruebas, "08_chi_cuadrado.csv")

# ---- 6. Puntajes de Brier y logarítmico ---------------------------------
#   Brier = (1/n) sum_i sum_h (P_ih - o_ih)^2
#   Log   = -(1/n) sum_i ln P_i(observado); si la causa es ambigua
#           (salida que cruza el umbral), se usa P_i1 + P_i2.
brier_i <- function(P) rowSums((P - obs)^2)
log_i <- function(P) -log(pmax(rowSums(P * (obs > 0)), 1e-12))
tab_puntajes <- bind_rows(lapply(names(metodos), function(mt)
  data.frame(metodo = mt, Brier = mean(brier_i(metodos[[mt]])), Log = mean(log_i(metodos[[mt]])))))
print(tab_puntajes, digits = 6)
guardar_val(tab_puntajes, "08_puntajes.csv")

# Diferencias de puntajes frente a M, bootstrap pareado por empresa
n_emp <- suma_emp(rep(1, nrow(val)))
dif <- bind_rows(lapply(setdiff(names(metodos), "M"), function(mt) bind_rows(lapply(c("Brier", "Log"), function(p) {
  f <- if (p == "Brier") brier_i else log_i
  d_i <- f(metodos[[mt]]) - f(metodos$M)
  db <- as.numeric(suma_emp(d_i) %*% W) / as.numeric(n_emp %*% W)
  data.frame(comparacion = paste(mt, "- M"), puntaje = p, media = mean(d_i),
             inf = quantile(db, 0.025), sup = quantile(db, 0.975), prop_positivas = mean(db > 0))
}))))
print(dif, digits = 4)
guardar_val(dif, "08_diferencias_puntajes.csv")

# ---- 7. Incertidumbre total: reajuste del modelo -----------------------
# En cada réplica se remuestrean empresas de ESTIMACIÓN (se reajustan los
# GAM) y, de forma independiente, empresas de VALIDACIÓN.  Se aplica a
# M, U y R, que dependen de las intensidades generales.
set.seed(SEMILLA + 1)
emp_est <- unique(base_est$empresa_ruc)
id_est <- split(seq_len(nrow(base_est)), base_est$empresa_ruc)
tot <- bind_rows(lapply(seq_len(B_TOTAL), function(b) {
  bb <- base_est[unlist(id_est[sample(length(emp_est), replace = TRUE)], use.names = FALSE), ]
  mb <- tryCatch(ajustar_gam(celdas_causa(bb)), error = function(e) NULL)
  if (is.null(mb)) return(NULL)
  fb <- function(t) intensidades(t, mb)
  wv <- tabulate(sample(length(emp), replace = TRUE), length(emp))[ie]
  q <- tabla_qx(fb, raiz = 1)
  bind_rows(lapply(list(M = prob_cerrada, U = prob_unidecremental, R = prob_rotacion_fija), function(f) {
    P <- prob_malla(val$t_ini, fb, f)
    data.frame(h = 0:3, AE = colSums(obs * wv) / colSums(P * wv),
               Brier = sum(brier_i(P) * wv) / sum(wv), Log = sum(log_i(P) * wv) / sum(wv))
  }), .id = "metodo") %>%
    mutate(b = b, q1_0 = q$q1[1], q1_1 = q$q1[2], q2_25 = q$q2[26], q3_0 = q$q3[1],
           l20 = q$l_t[21], l25 = q$l_t[26], jp_carrera = sum(q$d2), muerte_carrera = sum(q$d3))
}))
ic_total <- tot %>% group_by(metodo, h) %>%
  summarise(inf = quantile(AE, 0.025), sup = quantile(AE, 0.975), .groups = "drop")
guardar_val(ic_total, "08_ic_total_AE.csv")
w_tot <- tot %>% filter(h == 0) %>% select(b, metodo, Brier, Log) %>%
  pivot_wider(names_from = metodo, values_from = c(Brier, Log))
dif_tot <- bind_rows(lapply(c("U", "R"), function(mt) data.frame(
  comparacion = paste(mt, "- M"),
  Brier_inf = quantile(w_tot[[paste0("Brier_", mt)]] - w_tot$Brier_M, 0.025),
  Brier_sup = quantile(w_tot[[paste0("Brier_", mt)]] - w_tot$Brier_M, 0.975),
  Log_inf = quantile(w_tot[[paste0("Log_", mt)]] - w_tot$Log_M, 0.025),
  Log_sup = quantile(w_tot[[paste0("Log_", mt)]] - w_tot$Log_M, 0.975))))
guardar_val(dif_tot, "08_ic_total_puntajes.csv")
ic_tabla <- tot %>% filter(metodo == "M", h == 0) %>%
  summarise(across(q1_0:muerte_carrera, list(inf = ~ quantile(.x, 0.025), sup = ~ quantile(.x, 0.975))))
guardar_val(ic_tabla, "08_ic_total_tabla.csv")
guardar_val(data.frame(replicas = n_distinct(tot$b)), "08_replicas_total.csv")

# ---- 8. Figura: A/E por antigüedad ----------------------------------------
fa <- ae_largo %>% filter(dimension == "antiguedad", metodo %in% c("M", "U", "R", "MS"), e > 0) %>%
  mutate(estado = factor(ESTADOS[h + 1], ESTADOS), metodo = factor(NOMBRES[metodo], NOMBRES),
         grupo = factor(grupo, levels(banda_ts(0))))
g <- ggplot(fa, aes(grupo, AE, colour = metodo)) + geom_hline(yintercept = 1, linetype = 3) +
  geom_pointrange(aes(ymin = inf, ymax = sup), position = position_dodge(width = 0.6), size = 0.2) +
  facet_wrap(~ estado, scales = "free_y") +
  labs(x = "Banda de antigüedad al inicio del año (años)", y = "Razón A/E (IC 95 % bootstrap por empresa)",
       colour = NULL) +
  theme_minimal() + theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1))
guardar_fig(g, "validacion_AE_antiguedad.pdf", w = 8, h = 6)
saveRDS(list(val = val, metodos = metodos, obs = obs), file.path(DIR_VAL, "validacion.rds"))

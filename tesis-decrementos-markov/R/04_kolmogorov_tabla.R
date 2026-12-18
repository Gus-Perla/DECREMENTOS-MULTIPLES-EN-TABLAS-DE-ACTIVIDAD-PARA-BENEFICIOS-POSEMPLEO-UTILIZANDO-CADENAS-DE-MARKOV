# =====================================================================
#  04_kolmogorov_tabla.R
#  Construye, a partir de las intensidades graduadas mu_{0,h}(t):
#   (a) la TABLA ANUAL DE TRANSICIONES (tabla Qx) por antigüedad
#         P_{0,h}(t) = P(X(t+1) = h | X(t) = 0),  t = 0, ..., 40,
#       resolviendo la ecuación hacia adelante de Kolmogorov;
#   (b) la TABLA DE DECREMENTOS MÚLTIPLES (tabla de actividad) con raíz
#       l_0 = 100 000, usando Chapman-Kolmogorov:
#         P(0, t+1) = P(0, t) P(t, t+1);
#   (c) la comparación con la conversión unidecremental y con la
#       rotación fija de 11.8 %, en diferencias absolutas y relativas;
#   (d) la verificación de que los tres métodos numéricos coinciden,
#       también para antigüedades iniciales no enteras que cruzan los
#       umbrales de 20 y 25 años.
#  Salidas: 04_*.csv y figuras.
# =====================================================================
source(file.path(DIR_TESIS, "R", "00_configuracion.R"), encoding = "UTF-8")
source(file.path(DIR_TESIS, "R", "funciones_markov.R"), encoding = "UTF-8")
modelos <- readRDS(file.path(DIR_SALIDA, "modelos_gam.rds"))
intensidades <- readRDS(file.path(DIR_SALIDA, "funcion_intensidades.rds"))
fun_mu <- function(t) intensidades(t, modelos)

# ---- 1. Ejemplo: matriz P(t, t+1) para t = 20 años de servicio ---------
P_ej <- ode_kolmogorov(20, fun_mu)
cat("\nMatriz P(20, 21) (EDO de Kolmogorov):\n"); print(round(P_ej, 6))
guardar_csv(as.data.frame(P_ej) %>% mutate(desde = 0:3, .before = 1),
            "04_ejemplo_matriz_P_t20.csv")

# ---- 2. Verificación de los tres métodos --------------------------------
verif <- lapply(0:TS_MAX, function(t0) {
  p_ode <- ode_kolmogorov(t0, fun_mu)[1, ]
  p_exp <- producto_exponenciales(t0, fun_mu, n = 12)[1, ]
  p_cer <- prob_cerrada(t0, 1, fun_mu, n = 12)[1, ]
  data.frame(t = t0, dif_ode_vs_exp = max(abs(p_ode - p_exp)),
             dif_exp_vs_cerrada = max(abs(p_exp - p_cer)),
             suma_fila = sum(p_ode))
}) %>% bind_rows()
cat("Máx. |EDO - exponenciales| =", max(verif$dif_ode_vs_exp),
    "  Máx. |exponenciales - cerrada| =", max(verif$dif_exp_vs_cerrada), "\n")
guardar_csv(verif, "04_verificacion_metodos.csv")

# Convergencia con orígenes no enteros cuya ventana cruza 20 o 25 años:
# error frente a una solución de referencia (n = 768), con y sin cortar
# el intervalo en el umbral
s_ne <- c(0.3, 19.6, 19.95, 24.4, 24.9)
ref <- prob_cerrada(s_ne, 1, fun_mu, n = 768)
conv <- lapply(c(3, 6, 12, 24, 48), function(n) {
  con <- prob_cerrada(s_ne, 1, fun_mu, n = n)
  sin <- prob_cerrada(s_ne, 1, fun_mu, n = n, cortar = FALSE)
  data.frame(n = n, s = s_ne, err_con_corte = apply(abs(con - ref), 1, max),
             err_sin_corte = apply(abs(sin - ref), 1, max))
}) %>% bind_rows()
print(conv, digits = 3)
guardar_csv(conv, "04_convergencia_no_enteros.csv")

# ---- 3. Tabla anual de transiciones (tabla Qx) --------------------------
t_tab <- 0:TS_MAX
P_mk <- prob_cerrada(t_tab, rep(1, length(t_tab)), fun_mu, n = 12)
P_ud <- prob_unidecremental(t_tab, rep(1, length(t_tab)), fun_mu, n = 12)
P_rf <- prob_rotacion_fija(t_tab, rep(1, length(t_tab)), fun_mu)
mu_medio <- fun_mu(t_tab + 0.5)
tabla <- data.frame(t = t_tab,
                    mu01 = mu_medio[, 1], mu02 = mu_medio[, 2], mu03 = mu_medio[, 3],
                    P_mk,
                    q01_unidec = P_ud[, "p01"], q02_unidec = P_ud[, "p02"],
                    q03_unidec = P_ud[, "p03"], p00_unidec = P_ud[, "p00"],
                    q01_fija = P_rf[, "p01"], p00_fija = P_rf[, "p00"]) %>%
  mutate(suma = p00 + p01 + p02 + p03,
         dif_abs_q3 = q03_unidec - p03, dif_rel_q3 = q03_unidec / p03 - 1,
         dif_abs_q1 = q01_unidec - p01, dif_rel_q1 = ifelse(p01 > 0, q01_unidec / p01 - 1, NA))
stopifnot(max(abs(tabla$suma - 1)) < 1e-10)
print(as.data.frame(tabla %>% select(t, p00, p01, p02, p03, q01_unidec, q03_unidec)),
      digits = 4)
guardar_csv(tabla, "04_tabla_transiciones.csv")
guardar_csv(tabla_qx(fun_mu), "04_tabla_qx_general.csv")
guardar_csv(tabla_qx(fun_mu, metodo = prob_unidecremental), "04_tabla_qx_unidecremental.csv")
guardar_csv(tabla_qx(fun_mu, metodo = prob_rotacion_fija), "04_tabla_qx_rotacion_11_8.csv")

# Efecto de la extrapolación en el primer año: con el valor del borde del
# soporte (constante) frente a extender la tendencia del spline
mod_sin_soporte <- modelos; mod_sin_soporte$soporte <- NULL
P_ext <- prob_cerrada(0:2, 1, function(t) intensidades(t, mod_sin_soporte))
guardar_csv(data.frame(t = 0:2, constante = P_mk[1:3, "p01"], spline = P_ext[, "p01"]),
            "04_extrapolacion_t0.csv")

# ---- 4. Tabla de decrementos múltiples (tabla de actividad) -------------
# l_{t+1} = l_t P_{0,0}(t);  d_t^{(h)} = l_t P_{0,h}(t)
raiz <- 100000
l <- raiz * cumprod(c(1, tabla$p00))[seq_along(t_tab)]
actividad <- data.frame(t = t_tab, l_t = l,
                        d1 = l * tabla$p01, d2 = l * tabla$p02, d3 = l * tabla$p03) %>%
  mutate(l_t1 = l_t - d1 - d2 - d3)
guardar_csv(actividad, "04_tabla_actividad.csv")
# horizonte de la tabla: proporciones acumuladas hasta 41 años de servicio
horiz <- data.frame(horizonte = TS_MAX + 1, sin_JP = sum(actividad$d1) / raiz,
                    con_JP = sum(actividad$d2) / raiz, muerte = sum(actividad$d3) / raiz,
                    activos_al_final = tail(actividad$l_t1, 1) / raiz,
                    l20 = actividad$l_t[actividad$t == 20], l25 = actividad$l_t[actividad$t == 25])
guardar_csv(horiz, "04_resumen_horizonte.csv")

# Comprobación de Chapman-Kolmogorov: P_{0,h}(0, T) acumulado año a año
# frente a resolver directamente la EDO en [0, T].
ck <- lapply(c(1, 5, 10, 20, 25, 30), function(T) {
  directo <- prob_cerrada(0, T, fun_mu, n = 12 * T)[1, ]
  acumulado <- c(actividad$l_t1[T], cumsum(actividad$d1)[T],
                 cumsum(actividad$d2)[T], cumsum(actividad$d3)[T]) / raiz
  data.frame(T = T, max_dif = max(abs(directo - acumulado)))
}) %>% bind_rows()
print(ck)
guardar_csv(ck, "04_verificacion_chapman_kolmogorov.csv")

# ---- 5. Figuras -----------------------------------------------------------
g <- tabla %>%
  select(t, p01, p02, p03) %>%
  pivot_longer(-t, names_to = "h", values_to = "P") %>%
  mutate(h = recode(h, p01 = "P[0,1](t): salida sin JP", p02 = "P[0,2](t): salida con JP",
                    p03 = "P[0,3](t): muerte")) %>%
  ggplot(aes(t, P)) + geom_line() + geom_point(size = 0.8) +
  geom_vline(xintercept = UMBRALES, linetype = 3) +
  facet_wrap(~ h, scales = "free_y", ncol = 1) +
  labs(x = "Antigüedad t al inicio del año (años de servicio)", y = "Probabilidad anual") +
  theme_minimal()
guardar_fig(g, "probabilidades_anuales.pdf", w = 7, h = 7)

g2 <- ggplot(actividad, aes(t, l_t)) + geom_step() +
  labs(x = "Antigüedad t (años de servicio)", y = expression(l[t])) + theme_minimal()
guardar_fig(g2, "tabla_actividad_lt.pdf")

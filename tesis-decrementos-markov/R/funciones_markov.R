# =====================================================================
#  funciones_markov.R
#  Probabilidades de transición P_{g,h}(s,u) del modelo de decrementos
#  múltiples en la escala de tiempo de servicio.
#
#  Para un trabajador con antigüedad t al inicio del periodo, el reloj
#  del proceso es la propia antigüedad:  Q(u) = Q(t + u),  0 <= u <= a,
#  y P resuelve la ecuación hacia adelante de Kolmogorov
#      d/du P(0,u) = P(0,u) Q(u),   P(0,0) = I.
#  Las intensidades son discontinuas en 20 y 25 años de servicio
#  (mu_{0,2} empieza en 20 y mu_{0,1} termina en 25); por eso todos los
#  métodos dividen el intervalo exactamente en esos umbrales.
#  Se implementan tres caminos que deben coincidir numéricamente:
#    (1) ode_kolmogorov(): integración numérica de la EDO (deSolve);
#    (2) producto_exponenciales(): Q constante por tramos y producto de
#        exponenciales matriciales (expm);
#    (3) prob_cerrada(): fórmula cerrada para el estado 0 (único estado
#        transitorio), vectorizada para muchos registros.
#  'fun_mu(t)' devuelve una matriz n x 3 con (mu01, mu02, mu03).
# =====================================================================

# Matriz de intensidades Q a partir de (mu01, mu02, mu03)
matriz_Q <- function(mu) {
  Q <- matrix(0, 4, 4, dimnames = list(0:3, 0:3))
  Q[1, 2:4] <- mu
  Q[1, 1] <- -sum(mu)
  Q
}

# Subtramos de [lo, hi] cortados en los umbrales 20 y 25 (vectorizado):
# devuelve una lista de pares (inicio, longitud); los de longitud cero
# no aportan nada.
subtramos <- function(lo, hi) {
  m1 <- pmin(pmax(UMBRALES[1], lo), hi); m2 <- pmin(pmax(UMBRALES[2], lo), hi)
  list(list(ini = lo, L = m1 - lo), list(ini = m1, L = m2 - m1), list(ini = m2, L = hi - m2))
}

# (1) Ecuación hacia adelante de Kolmogorov resuelta con deSolve, por
#     separado entre umbrales y encadenada con Chapman-Kolmogorov
ode_kolmogorov <- function(t0, fun_mu, a = 1) {
  derivada <- function(u, p, parms) {
    P <- matrix(p, 4, 4)
    list(as.vector(P %*% matriz_Q(as.numeric(fun_mu(u)))))
  }
  cortes <- sort(unique(c(t0, UMBRALES[UMBRALES > t0 & UMBRALES < t0 + a], t0 + a)))
  P <- diag(4)
  for (k in seq_len(length(cortes) - 1)) {
    sol <- deSolve::ode(y = as.vector(P), times = cortes[k:(k + 1)],
                        func = derivada, parms = NULL,
                        method = "lsoda", rtol = 1e-10, atol = 1e-12)
    P <- matrix(sol[2, -1], 4, 4)
  }
  dimnames(P) <- list(0:3, 0:3)
  P
}

# (2) Q constante en cada subtramo (valor en el punto medio) de n
#     subintervalos de longitud a/n cortados en los umbrales
producto_exponenciales <- function(t0, fun_mu, a = 1, n = 12) {
  P <- diag(4)
  for (k in seq_len(n)) {
    for (p in subtramos(t0 + (k - 1) * a / n, t0 + k * a / n)) {
      if (p$L > 0) P <- P %*% expm::expm(matriz_Q(as.numeric(fun_mu(p$ini + p$L / 2))) * p$L)
    }
  }
  dimnames(P) <- list(0:3, 0:3)
  P
}

# (3) Fórmula cerrada vectorizada.  Con Q constante por tramos y un
#     único estado transitorio, en cada subtramo de longitud L:
#       p00 <- p00 * exp(-mu_tot * L)
#       P_{0h} += p00_anterior * mu_h/mu_tot * (1 - exp(-mu_tot * L))
#     'cortar = FALSE' reproduce la versión sin cortes (solo para mostrar
#     el error que introduce un tramo que contiene un umbral).
prob_cerrada <- function(t, a, fun_mu, n = 12, cortar = TRUE) {
  m <- length(t); a <- rep_len(a, m)
  p00 <- rep(1, m)
  q <- matrix(0, m, 3, dimnames = list(NULL, c("p01", "p02", "p03")))
  for (k in seq_len(n)) {
    lo <- t + (k - 1) * a / n; hi <- t + k * a / n
    piezas <- if (cortar) subtramos(lo, hi) else list(list(ini = lo, L = hi - lo))
    for (p in piezas) {
      mu <- fun_mu(p$ini + p$L / 2)
      mu_tot <- rowSums(mu)
      salida <- 1 - exp(-mu_tot * p$L)
      q <- q + p00 * mu / ifelse(mu_tot > 0, mu_tot, 1) * salida
      p00 <- p00 * exp(-mu_tot * p$L)
    }
  }
  cbind(p00 = p00, q)
}

# Integrales de las intensidades por causa, int_t^{t+a} mu_{0,h}
integral_mu <- function(t, a, fun_mu, n = 12) {
  a <- rep_len(a, length(t)); int_mu <- matrix(0, length(t), 3)
  for (k in seq_len(n))
    for (p in subtramos(t + (k - 1) * a / n, t + k * a / n))
      int_mu <- int_mu + fun_mu(p$ini + p$L / 2) * p$L
  int_mu
}

# Enfoque unidecremental tradicional: cada causa se convierte por
# separado, como si actuara sola,  q'_h = 1 - exp(-int mu_h),
# y la probabilidad de permanecer se toma como 1 - sum_h q'_h.
prob_unidecremental <- function(t, a, fun_mu, n = 12) {
  q <- 1 - exp(-integral_mu(t, a, fun_mu, n))
  colnames(q) <- c("p01", "p02", "p03")
  cbind(p00 = 1 - rowSums(q), q)
}

# Práctica por defecto: rotación anual constante (11.8 %) para la salida
# sin JP mientras el trabajador tiene menos de 25 años de servicio (en
# proporción a la parte del año antes de 25), y salida con JP y muerte
# convertidas por separado como en el enfoque unidecremental.
prob_rotacion_fija <- function(t, a, fun_mu, q_rot = ROTACION_DEFECTO, n = 12) {
  a <- rep_len(a, length(t))
  q <- 1 - exp(-integral_mu(t, a, fun_mu, n))
  frac <- pmax(0, pmin(t + a, TS_JP_COMPLETA) - t) / a
  q[, 1] <- q_rot * frac
  colnames(q) <- c("p01", "p02", "p03")
  cbind(p00 = 1 - rowSums(q), q)
}

# Tabla Qx por antigüedad t = 0, ..., TS_MAX: probabilidades anuales
# p_t^(tau) y q_t^(h) (decrementos múltiples) y la tabla de actividad
tabla_qx <- function(fun_mu, t_tab = 0:TS_MAX, raiz = 100000, metodo = prob_cerrada) {
  P <- metodo(t_tab, 1, fun_mu, n = 12)
  l <- raiz * cumprod(c(1, P[, "p00"]))[seq_along(t_tab)]
  data.frame(t = t_tab, p_tau = P[, "p00"], q1 = P[, "p01"], q2 = P[, "p02"], q3 = P[, "p03"],
             q_tau = 1 - P[, "p00"], l_t = l, d1 = l * P[, "p01"], d2 = l * P[, "p02"],
             d3 = l * P[, "p03"])
}

# P_{0,h}(s, t) para todos los t de una malla desde un origen s, con la
# misma recursión cerrada (la malla incluye los umbrales 20 y 25).
prob_desde <- function(s, t_max, fun_mu, paso = 1 / 48) {
  v <- sort(unique(c(seq(s, t_max, by = paso), UMBRALES[UMBRALES > s & UMBRALES < t_max], t_max)))
  ini <- head(v, -1); L <- diff(v)
  mu <- fun_mu(ini + L / 2); mt <- rowSums(mu)
  sobr <- exp(-mt * L); p00_ant <- c(1, cumprod(sobr))[seq_along(L)]
  fr <- ifelse(mt > 0, (1 - sobr) / mt, L)
  data.frame(t = c(s, v[-1]), p00 = c(1, cumprod(sobr)),
             p01 = c(0, cumsum(p00_ant * mu[, 1] * fr)),
             p02 = c(0, cumsum(p00_ant * mu[, 2] * fr)),
             p03 = c(0, cumsum(p00_ant * mu[, 3] * fr)))
}

# =====================================================================
#  funciones_aj.R
#  Datos en la escala de antigüedad y estimador de Aalen-Johansen
#  (scripts 05 y 06).
# =====================================================================
datos_aj <- function(b) b %>%
  mutate(tstart = t_ini,
         tstop  = tau,                       # antigüedad imputada del evento
         evento = factor(ifelse(censura | destino == 0, "censura",
                                as.character(destino)),
                         levels = c("censura", "1", "2", "3")),
         id = row_number()) %>%
  filter(tstop > tstart)

# Cálculo directo del estimador (modelo acíclico con un solo estado
# transitorio):  dA_h(u) = dN_h(u) / Y(u),
#   P00(s,t) = prod_{s<u<=t} (1 - sum_h dA_h(u)),
#   P0h(s,t) = sum_{s<u<=t} P00(s,u-) dA_h(u).
# Coincide con survfit (se verifica abajo) y es rápido para el bootstrap.
aj_directo <- function(d, s, tiempos) {
  ev <- d %>% filter(evento != "censura", tstop > s) %>%
    group_by(u = tstop, evento) %>% summarise(n = sum(peso), .groups = "drop")
  u <- sort(unique(ev$u))
  o1 <- order(d$tstart); o2 <- order(d$tstop)
  w1 <- c(0, cumsum(d$peso[o1])); w2 <- c(0, cumsum(d$peso[o2]))
  Y <- w1[findInterval(u, d$tstart[o1], left.open = TRUE) + 1] -
       w2[findInterval(u, d$tstop[o2], left.open = TRUE) + 1]
  dA <- sapply(c("1", "2", "3"), function(h) {
    x <- ev[ev$evento == h, ]; v <- numeric(length(u)); v[match(x$u, u)] <- x$n; v / Y })
  S <- cumprod(1 - rowSums(dA)); S_ant <- c(1, head(S, -1))
  k <- findInterval(tiempos, u)
  P <- sapply(1:3, function(h) c(0, cumsum(S_ant * dA[, h]))[k + 1])
  data.frame(s = s, t = tiempos, P01 = P[, 1], P02 = P[, 2], P03 = P[, 3])
}


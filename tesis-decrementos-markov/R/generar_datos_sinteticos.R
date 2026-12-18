# =====================================================================
#  generar_datos_sinteticos.R
#  Genera dos bases SIMULADAS con la misma estructura que los estudios
#  actuariales usados en la tesis, para poder ejecutar todo el flujo sin
#  los datos reales (que son confidenciales y no se publican).
#
#  Los datos son inventados: ninguna empresa, persona, RUC ni código
#  corresponde a casos reales. Los resultados que se obtienen con ellos
#  NO reproducen los números de la tesis; solo permiten comprobar que el
#  código corre de principio a fin y ver qué produce cada paso.
#
#  Uso, desde la carpeta del repositorio:
#     source("R/generar_datos_sinteticos.R", encoding = "UTF-8")
#     Sys.setenv(TESIS_SINTETICO = "1")
#     source("R/main.R", encoding = "UTF-8")
#  Escribe en datos_sinteticos/ los archivos
#     estudios_actuariales_500_empresas_2018_2025.csv.gz      (estimación)
#     estudios_actuariales_150_nuevas_empresas_2018_2025.csv.gz (validación)
# =====================================================================
if (!exists("DIR_TESIS")) DIR_TESIS <- getwd()
DIR_SINT <- file.path(DIR_TESIS, "datos_sinteticos")
dir.create(DIR_SINT, showWarnings = FALSE, recursive = TRUE)

# ---- Parámetros de la simulación ----------------------------------------
ANIO_INICIO <- 1975          # la población se simula desde aquí ...
ANIOS_REG   <- 2018:2025     # ... pero solo se registran estos estudios
# secciones CIIU y factor de rotación de cada una (D baja muy rápido;
# J y S tienen un repunte entre 14 y 19 años de servicio)
SECCIONES <- data.frame(
  seccion = c("D", "C", "G", "J", "I", "S"),
  codigo  = c("D3510", "C1050", "G4711", "J6201", "I5610", "S9602"),
  factor  = c(0.55, 0.80, 1.00, 1.00, 1.50, 1.35),
  repunte = c(0, 0, 0, 1, 0, 1))

# Intensidades por año de servicio t (y edad x para la JP y la muerte)
mu1 <- function(t, sec) {                       # salida sin JP
  m <- (0.30 * exp(-0.30 * t) + 0.07 * exp(-0.04 * t)) * SECCIONES$factor[sec]
  m <- m * ifelse(SECCIONES$seccion[sec] == "D", exp(-0.25 * pmin(t, 6)), 1)
  m <- m + SECCIONES$repunte[sec] * 0.05 * exp(-((t - 17)^2) / 4)
  ifelse(t < 25, m, 0)
}
mu2 <- function(t, x) {                         # salida con JP
  base <- ifelse(t < 20, 0,
          ifelse(t < 25, 0.02 + 0.004 * (t - 20), pmin(0.06 + 0.012 * (t - 25), 0.35)))
  ifelse(t >= 20 & x >= 65, base + 0.30, base)
}
mu3 <- function(x) 0.0004 * exp(0.085 * (x - 40))   # muerte

hex64 <- function(n) vapply(seq_len(n), function(i)
  paste(sample(c(0:9, letters[1:6]), 64, replace = TRUE), collapse = ""), character(1))

simular_base <- function(empresas_por_seccion, semilla) {
  set.seed(semilla)
  emp <- do.call(rbind, lapply(seq_len(nrow(SECCIONES)), function(s)
    data.frame(sec = s, tam = round(runif(empresas_por_seccion[s], 20, 130)),
               fragilidad = exp(rnorm(empresas_por_seccion[s], 0, 0.6)))))
  emp$id <- seq_len(nrow(emp))
  emp$ruc <- sprintf("17%s9%06d001", sample(0:9, nrow(emp), TRUE),
                     sample(1e5:999999, nrow(emp)))
  emp$ruc <- substr(emp$ruc, 1, 13)
  emp$nombre <- sprintf("EMPRESA SINTETICA %03d", emp$id)

  # trabajadores: empresa, fecha de ingreso, edad al ingreso, estado
  w <- data.frame(emp = integer(0), ingreso = as.Date(character(0)),
                  edad_ing = numeric(0), activo = logical(0),
                  estado = character(0), anio_salida = integer(0))
  registros <- list()
  for (y in ANIO_INICIO:max(ANIOS_REG)) {
    ini <- as.Date(sprintf("%d-01-01", y)); fin <- as.Date(sprintf("%d-12-31", y))
    # contrataciones del año, para acercar cada empresa a su tamaño objetivo
    act <- tabulate(w$emp[w$activo], nbins = nrow(emp))
    n_new <- pmax(0, round(emp$tam * 1.02 - act)) + rpois(nrow(emp), emp$tam * 0.03)
    nuevos <- data.frame(emp = rep(emp$id, n_new),
                         ingreso = ini + sample(0:364, sum(n_new), TRUE),
                         edad_ing = runif(sum(n_new), 18, 45), activo = TRUE,
                         estado = "activo", anio_salida = NA_integer_)
    w <- rbind(w, nuevos)
    # simulación de salidas durante el año (intensidad constante en el año)
    i <- which(w$activo)
    t0 <- pmax(0, as.numeric(ini - w$ingreso[i]) / 365.25)
    expuesto <- pmin(1, as.numeric(fin - pmax(w$ingreso[i], ini) + 1) / 365.25)
    tm <- t0 + expuesto / 2
    xm <- w$edad_ing[i] + tm
    sec <- emp$sec[w$emp[i]]; fr <- emp$fragilidad[w$emp[i]]
    m1 <- mu1(tm, sec) * fr; m2 <- mu2(tm, xm); m3 <- mu3(xm)
    mt <- m1 + m2 + m3
    sale <- runif(length(i)) < 1 - exp(-mt * expuesto)
    causa <- ifelse(!sale, 0L, vapply(seq_along(i), function(k)
      if (sale[k]) sample(1:3, 1, prob = c(m1[k], m2[k], m3[k])) else 0L, integer(1)))
    traspaso <- !sale & runif(length(i)) < 0.002
    w$activo[i[sale | traspaso]] <- FALSE
    w$estado[i[causa == 1]] <- "salida"; w$estado[i[causa == 2]] <- "jubilado"
    w$estado[i[causa == 3]] <- "muerto"; w$estado[i[traspaso]] <- "traspaso"
    w$anio_salida[i[sale | traspaso]] <- y

    if (y %in% ANIOS_REG) {
      ts_fin <- as.numeric(fin - w$ingreso) / 365.25
      edad <- floor(w$edad_ing + ts_fin)
      # activos al 31/12 (tipos 4, 3, 2 según la antigüedad)
      a <- which(w$activo)
      tipo_a <- ifelse(ts_fin[a] < 10, 4L, ifelse(ts_fin[a] < 25, 3L, 2L))
      # salidas del año: 5 (salida), 7 (finiquito con JP proporcional entre
      # 20 y 25 años), 0 (jubilado pendiente), 6 (fallecido), 11 (traspaso)
      s <- which(!w$activo & w$anio_salida %in% y)
      tipo_s <- with(w[s, ], ifelse(estado == "muerto", 6L,
                     ifelse(estado == "traspaso", 11L,
                     ifelse(estado == "salida", 5L,
                     ifelse(ts_fin[s] < 25, 7L, 0L)))))
      # una parte de las salidas sin JP no se registra (activos que desaparecen)
      ok <- !(tipo_s == 5L & runif(length(s)) < 0.05)
      s <- s[ok]; tipo_s <- tipo_s[ok]
      # stock de jubilados de años anteriores (tipo 1, pensionista)
      j <- which(w$estado == "jubilado" & !is.na(w$anio_salida) & w$anio_salida < y &
                 w$anio_salida >= y - 6)
      idx <- c(a, s, j); tipo <- c(tipo_a, tipo_s, rep(1L, length(j)))
      registros[[as.character(y)]] <- data.frame(
        fila = idx, anio_valoracion = y, tipo = tipo,
        ts_jubilacion = round(ts_fin[idx], 2), edad = edad[idx])
    }
  }
  reg <- do.call(rbind, registros)
  w$persona_id_anon <- hex64(nrow(w))
  reg$persona_id_anon <- w$persona_id_anon[reg$fila]
  reg$empresa_ruc <- emp$ruc[w$emp[reg$fila]]
  reg$empresa_nombre <- emp$nombre[w$emp[reg$fila]]
  reg$ciiu <- SECCIONES$codigo[emp$sec[w$emp[reg$fila]]]
  reg$fecha_ingreso_jubilacion <- w$ingreso[reg$fila]
  # imperfecciones como las de la base real: antigüedad en cero y fecha
  # de ingreso faltante en algunos registros
  k <- sample(nrow(reg), round(0.01 * nrow(reg))); reg$ts_jubilacion[k] <- 0
  k <- sample(nrow(reg), round(0.003 * nrow(reg))); reg$fecha_ingreso_jubilacion[k] <- NA
  reg <- reg[order(reg$empresa_ruc, reg$persona_id_anon, reg$anio_valoracion),
             c("persona_id_anon", "empresa_ruc", "empresa_nombre", "anio_valoracion",
               "fecha_ingreso_jubilacion", "ts_jubilacion", "tipo", "edad", "ciiu")]
  rownames(reg) <- NULL
  reg
}

est <- simular_base(empresas_por_seccion = rep(25, nrow(SECCIONES)), semilla = 2026)
val <- simular_base(empresas_por_seccion = rep(8, nrow(SECCIONES)), semilla = 2027)

readr::write_csv(est, file.path(DIR_SINT, "estudios_actuariales_500_empresas_2018_2025.csv.gz"))
readr::write_csv(val, file.path(DIR_SINT, "estudios_actuariales_150_nuevas_empresas_2018_2025.csv.gz"))
cat("Bases sintéticas escritas en", DIR_SINT, "\n",
    " estimación:", nrow(est), "registros de", length(unique(est$empresa_ruc)), "empresas\n",
    " validación:", nrow(val), "registros de", length(unique(val$empresa_ruc)), "empresas\n")
print(table(est$tipo))

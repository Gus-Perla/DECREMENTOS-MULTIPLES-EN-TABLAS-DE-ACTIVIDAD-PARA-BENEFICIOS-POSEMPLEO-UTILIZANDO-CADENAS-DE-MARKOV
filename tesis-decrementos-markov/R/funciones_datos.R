# =====================================================================
#  funciones_datos.R
#  Lectura y depuración de una base de estudios actuariales con las
#  columnas de 'estudios_actuariales_500_empresas_2018_2025':
#     persona_id_anon, empresa_ruc, anio_valoracion,
#     fecha_ingreso_jubilacion, ts_jubilacion, tipo, (edad, ciiu, ...)
#  Se usa tanto para la base de estimación (script 01) como para la
#  base de validación (script 08).
# =====================================================================

# ---- Lectura (.parquet, .csv o .csv.gz) ------------------------------
leer_base <- function(ruta) {
  ruta <- ruta_lectura(ruta)
  if (grepl("\\.parquet$", ruta)) {
    if (!requireNamespace("arrow", quietly = TRUE))
      stop("Instale el paquete 'arrow' para leer archivos .parquet")
    bruto <- arrow::read_parquet(ruta)
  } else {
    # todo se lee como texto (los RUC y códigos conservan sus ceros a la
    # izquierda) y las columnas que se usan se convierten abajo
    bruto <- readr::read_csv(ruta, show_col_types = FALSE,
                             col_types = readr::cols(.default = readr::col_character()))
  }
  necesarias <- c("persona_id_anon", "empresa_ruc", "anio_valoracion",
                  "fecha_ingreso_jubilacion", "ts_jubilacion", "tipo")
  faltan <- setdiff(necesarias, names(bruto))
  if (length(faltan) > 0) stop("Faltan columnas: ", paste(faltan, collapse = ", "))
  bruto %>%
    mutate(fecha_ingreso_jubilacion = as.Date(fecha_ingreso_jubilacion),
           tipo = as.integer(tipo),
           anio_valoracion = as.integer(anio_valoracion),
           ts_jubilacion = as.numeric(ts_jubilacion),
           edad = if ("edad" %in% names(.)) as.numeric(edad) else NA_real_,
           ciiu_seccion = if ("ciiu" %in% names(.)) substr(as.character(ciiu), 1, 1) else NA_character_)
}

# ---- Construcción de la base persona-año en riesgo -------------------
# Devuelve una lista con:
#   base    : un registro (o dos, si la causa es ambigua) por trabajador
#             activo al 1 de enero de cada año, con
#               t_ini  antigüedad al 1 de enero, t_fin = t_ini + 1,
#               causa  destino 0, 1, 2, 3 o NA (censura),
#               peso   1, o la fracción del año compatible con la causa
#                      cuando la ventana (t_ini, t_fin] cruza el umbral de JP,
#               [wa, wb] ventana en que pudo ocurrir el evento,
#               tau    antigüedad imputada del evento, wa + w (wb - wa),
#               E      exposición total y E1, E2, E3 por causa (tramos
#                      cortados en los intervalos de elegibilidad),
#               t1, t2, t3 antigüedad representativa de cada tramo;
#   control : cuadro de inclusión y exclusión y conteos de control.
preparar_base <- function(bruto, esc = ESC_BASE) {
  aud <- list()
  paso <- function(txt, n) aud[[length(aud) + 1]] <<- data.frame(paso = txt, registros = n)
  paso("Registros leídos", nrow(bruto))

  # (1) depuración de registros ------------------------------------------
  datos <- bruto %>% filter(tipo != -5)
  paso("Tipo -5 (indefinido) excluido", nrow(bruto) - nrow(datos))
  n0 <- nrow(datos)
  datos <- datos %>%
    distinct(empresa_ruc, persona_id_anon, anio_valoracion, tipo,
             fecha_ingreso_jubilacion, ts_jubilacion, .keep_all = TRUE)
  paso("Duplicados exactos colapsados", n0 - nrow(datos))
  # dos o más filas distintas para la misma empresa-persona-año: no hay
  # una regla justificable para elegir una, por lo que se excluyen
  datos <- datos %>% add_count(empresa_ruc, persona_id_anon, anio_valoracion, name = "n_clave")
  paso("Duplicados con información contradictoria excluidos", sum(datos$n_clave > 1))
  datos <- datos %>% filter(n_clave == 1) %>% select(-n_clave) %>%
    arrange(empresa_ruc, persona_id_anon, anio_valoracion)
  # fecha de ingreso faltante: se toma la del registro más cercano de la
  # misma persona en la misma empresa (anterior y, si no hay, posterior)
  falta <- is.na(datos$fecha_ingreso_jubilacion)
  datos <- datos %>% group_by(empresa_ruc, persona_id_anon) %>%
    tidyr::fill(fecha_ingreso_jubilacion, .direction = "downup") %>% ungroup()
  paso("Fecha de ingreso tomada de otro registro de la persona",
       sum(falta & !is.na(datos$fecha_ingreso_jubilacion)))

  # (2) fechas del año y desfase de la antigüedad en registros de salida:
  #     a veces la antigüedad está medida al 31/12 del año anterior.
  datos <- datos %>%
    mutate(
      ini = as.Date(paste0(anio_valoracion, "-01-01")),
      fin = as.Date(paste0(anio_valoracion, "-12-31")),
      dias_anio = as.numeric(fin - ini) + 1,
      ts_fechas = as.numeric(fin - fecha_ingreso_jubilacion) / 365.25,
      ts_imputada = (is.na(ts_jubilacion) | ts_jubilacion <= 0) &
                    !is.na(ts_fechas) & ts_fechas > 0,
      ts_jubilacion = ifelse(ts_imputada, ts_fechas, ts_jubilacion),
      desfase = ifelse(tipo %in% c(5, 6, 7, 11) & !is.na(ts_fechas) &
                         abs(ts_fechas - ts_jubilacion - 1) < 0.5, 1, 0),
      ts_fin = ts_jubilacion + desfase,          # antigüedad al 31/12
      dias_riesgo = ifelse(is.na(fecha_ingreso_jubilacion), NA_real_,
                           as.numeric(fin - pmax(fecha_ingreso_jubilacion, ini)) + 1),
      a = ifelse(is.na(dias_riesgo), pmin(1, ts_fin), dias_riesgo / dias_anio),
      a = pmin(1, pmax(a, 1 / dias_anio)))       # fracción del año en riesgo
  sin_ant <- is.na(datos$fecha_ingreso_jubilacion) &
    (is.na(datos$ts_jubilacion) | datos$ts_jubilacion <= 0)
  paso("Sin fecha de ingreso ni antigüedad: excluidos", sum(sin_ant))
  datos <- datos[!sin_ant, ] %>%
    filter(is.na(fecha_ingreso_jubilacion) | fecha_ingreso_jubilacion <= fin)

  # (3) registro anterior de la persona en la misma empresa
  datos <- datos %>%
    group_by(empresa_ruc, persona_id_anon) %>%
    mutate(tipo_prev = lag(tipo), anio_prev = lag(anio_valoracion),
           ts_prev = lag(ts_jubilacion)) %>%
    ungroup() %>%
    mutate(prev_activo = tipo_prev %in% TIPOS_ACTIVO,
           brecha = anio_valoracion - anio_prev)

  # (4) rol de cada registro del estudio del año
  directo <- datos %>%
    filter(tipo %in% c(TIPOS_ACTIVO, 5, 6, 7, 11)) %>%
    mutate(rol = case_when(tipo %in% TIPOS_ACTIVO ~ "permanece",
                           tipo %in% c(5, 7) ~ "salida",
                           tipo == 6 ~ "muerte",
                           tipo == 11 ~ "censura"),
           # salidas o muertes cuyo registro anterior ya no es de activo:
           # repeticiones del evento o personas que ya habían salido
           rol = ifelse(tipo %in% c(5, 6, 7) & !is.na(tipo_prev) & !prev_activo,
                        "repetido", rol))
  paso("Salidas o muertes cuyo registro anterior no es de activo: excluidas",
       sum(directo$rol == "repetido"))
  directo <- directo %>% filter(rol != "repetido")

  # tipos 0 y 1 (jubilados) y 8 (salida de periodo anterior): cuentan como
  # transición solo si el registro anterior es de un activo; si además es
  # del año inmediatamente anterior el enlace es consecutivo.
  enl <- datos %>% filter(tipo %in% c(TIPOS_JUBILADO, TIPO_SALIDA_PREVIA))
  enlaces <- enl %>%
    mutate(enlace = case_when(prev_activo & brecha == 1 ~ "consecutivo",
                              prev_activo & brecha > 1 ~ "con brecha",
                              TRUE ~ "stock (sin activo previo)")) %>%
    count(tipo, enlace)
  enlazados <- enl %>%
    filter(prev_activo) %>%
    mutate(a = 1, ts_fin = ts_prev + 1,       # antigüedad al 31/12 si la salida es del año
           rol = case_when(tipo %in% TIPOS_JUBILADO & brecha == 1 ~ "jp",
                           tipo %in% TIPOS_JUBILADO ~ "jp_brecha",
                           brecha == 1 ~ "salida",   # tipo 8: salida, no jubilación
                           TRUE ~ "salida_brecha"))
  paso("Jubilados o salidas previas sin activo previo (stock): excluidos",
       sum(!enl$prev_activo))
  paso("Enlaces activo -> jubilado o salida con brecha de más de un año",
       sum(enlazados$rol %in% c("jp_brecha", "salida_brecha")))

  base <- bind_rows(directo, enlazados)

  # (5) población activa al 1 de enero (a = 1)
  ingresos_anio <- base %>% filter(a < 1)
  paso("Ingresos del año (no están activos al 1 de enero): excluidos", nrow(ingresos_anio))
  base <- base %>% filter(a == 1) %>%
    mutate(t_ini = pmax(0, ts_fin - 1), anio = anio_valoracion) %>%
    filter(t_ini <= 50)

  # (6) activos que desaparecen del estudio siguiente sin registro
  sig <- datos %>% filter(tipo %in% TIPOS_ACTIVO) %>%
    transmute(empresa_ruc, persona_id_anon, anio_valoracion = anio_valoracion + 1L,
              t_ini = ts_jubilacion, edad = if ("edad" %in% names(datos)) edad + 1 else NA,
              ciiu_seccion, tipo = 5L)
  desaparecidos <- sig %>%
    semi_join(distinct(datos, empresa_ruc, anio_valoracion),
              by = c("empresa_ruc", "anio_valoracion")) %>%
    anti_join(datos, by = c("empresa_ruc", "persona_id_anon", "anio_valoracion")) %>%
    mutate(rol = "desaparecido", anio = anio_valoracion, a = 1)
  paso("Activos que desaparecen sin registro de salida", nrow(desaparecidos))

  # (7) escenario: tratamiento de desaparecidos y de enlaces con brecha
  if (esc$desap == "censura") base <- bind_rows(base, mutate(desaparecidos, rol = "censura"))
  if (esc$desap == "salida")  base <- bind_rows(base, mutate(desaparecidos, rol = "salida"))
  if (isTRUE(esc$brecha)) {
    base <- base %>% mutate(rol = recode(rol, jp_brecha = "jp", salida_brecha = "salida"))
  } else base <- base %>% filter(!rol %in% c("jp_brecha", "salida_brecha"))

  # (8) causa según la antigüedad al inicio y al cierre del año --------------
  #     u = antigüedad desde la que la salida da derecho a JP
  base <- base %>%
    mutate(id = row_number(), t_fin = t_ini + 1,
           u = case_when(rol == "salida" & tipo == 7 ~ esc$u7,
                         rol == "salida" ~ esc$u5,
                         rol == "jp" ~ TS_JP_PROPORCIONAL,
                         TRUE ~ NA_real_))
  s <- filter(base, rol == "salida"); j <- filter(base, rol == "jp")
  sx <- filter(s, t_ini < u, t_fin > u)
  pseudo <- bind_rows(
    filter(base, rol == "permanece") %>% mutate(causa = 0L, peso = 1, wa = t_ini, wb = t_fin, ambiguo = FALSE),
    filter(base, rol == "muerte") %>% mutate(causa = 3L, peso = 1, wa = t_ini, wb = t_fin, ambiguo = FALSE),
    filter(base, rol == "censura") %>% mutate(causa = NA_integer_, peso = 1, wa = t_ini, wb = t_fin, ambiguo = FALSE),
    filter(s, t_fin <= u) %>% mutate(causa = 1L, peso = 1, wa = t_ini, wb = t_fin, ambiguo = FALSE),
    filter(s, t_ini >= u) %>% mutate(causa = 2L, peso = 1, wa = t_ini, wb = t_fin, ambiguo = FALSE),
    # la ventana cruza el umbral: el evento ocurrió antes (causa 1) o
    # después (causa 2); con el momento del evento uniforme en el año,
    # los pesos son las fracciones de la ventana a cada lado del umbral
    sx %>% mutate(causa = 1L, peso = u - t_ini, wa = t_ini, wb = u, ambiguo = TRUE),
    sx %>% mutate(causa = 2L, peso = t_fin - u, wa = u, wb = t_fin, ambiguo = TRUE),
    # jubilados: la JP solo es posible desde 20 años de servicio
    filter(j, t_fin <= TS_JP_PROPORCIONAL) %>% mutate(causa = 1L, peso = 1, wa = t_ini, wb = t_fin, ambiguo = FALSE),
    filter(j, t_fin > TS_JP_PROPORCIONAL) %>%
      mutate(causa = 2L, peso = 1, wa = pmax(t_ini, TS_JP_PROPORCIONAL), wb = t_fin, ambiguo = FALSE))

  # (9) tiempo imputado del evento y exposición por causa ------------------
  #     elegibilidad: causa 1 en [0, 25), causa 2 en [20, Inf), causa 3 en [0, Inf)
  eleg <- list(c(0, TS_JP_COMPLETA), c(TS_JP_PROPORCIONAL, Inf), c(0, Inf))
  pseudo <- pseudo %>%
    mutate(censura = is.na(causa),
           tau = case_when(causa %in% 0L ~ t_fin,
                           censura ~ t_ini + esc$w,
                           TRUE ~ wa + esc$w * (wb - wa)),
           E = peso * (tau - t_ini),
           destino = causa, sale = !censura & causa > 0,
           d1 = peso * (causa %in% 1L), d2 = peso * (causa %in% 2L), d3 = peso * (causa %in% 3L),
           t_mid = t_ini + (tau - t_ini) / 2)
  for (h in 1:3) {
    i0 <- pmax(pseudo$t_ini, eleg[[h]][1]); i1 <- pmin(pseudo$tau, eleg[[h]][2])
    pseudo[[paste0("E", h)]] <- pmax(i1 - i0, 0) * pseudo$peso
    pseudo[[paste0("t", h)]] <- (i0 + pmax(i1, i0)) / 2
  }

  control <- list(
    auditoria = bind_rows(aud),
    enlaces = enlaces,
    ambiguos = data.frame(
      caso = c("Salida tipo 5/8 con ventana que cruza 25 años",
               "Salida tipo 5/8 entre 20 y 25 años (causal desconocida)",
               "Finiquito (tipo 7) entre 20 y 25 años",
               "Finiquito (tipo 7) con ventana que cruza 20 años",
               "Jubilado (tipos 0/1) con ventana que cruza 20 años",
               "Jubilado con antigüedad al cierre < 20 (asignado a causa 1)"),
      registros = c(sum(s$tipo != 7 & s$t_ini < 25 & s$t_fin > 25),
                    sum(s$tipo != 7 & s$t_ini >= 20 & s$t_fin <= 25),
                    sum(s$tipo == 7 & s$t_ini >= 20 & s$t_ini < 25),
                    sum(s$tipo == 7 & s$t_ini < 20 & s$t_fin > 20),
                    sum(j$t_ini < 20 & j$t_fin > 20),
                    sum(j$t_fin <= 20))),
    ingresos_excluidos = nrow(ingresos_anio),
    salidas_ingresos_excluidos = sum(ingresos_anio$rol %in% c("salida", "muerte", "jp")),
    activos_desaparecidos = nrow(desaparecidos),
    ts_imputadas = sum(datos$ts_imputada))
  list(base = pseudo, control = control)
}

# ---- Resultado anual por registro (validación) ------------------------
# o0..o3: indicador observado; fraccionario si la causa es ambigua.
resultado_registro <- function(base) {
  base %>% filter(!censura) %>%
    group_by(id) %>%
    summarise(empresa_ruc = first(empresa_ruc), anio = first(anio), t_ini = first(t_ini),
              edad = first(edad), ciiu_seccion = first(ciiu_seccion),
              o0 = sum(peso * (causa == 0)), o1 = sum(peso * (causa == 1)),
              o2 = sum(peso * (causa == 2)), o3 = sum(peso * (causa == 3)),
              ambiguo = any(ambiguo), .groups = "drop")
}

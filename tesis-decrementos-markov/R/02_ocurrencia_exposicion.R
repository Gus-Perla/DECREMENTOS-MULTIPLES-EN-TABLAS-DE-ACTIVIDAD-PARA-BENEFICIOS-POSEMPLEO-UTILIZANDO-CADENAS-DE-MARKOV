# =====================================================================
#  02_ocurrencia_exposicion.R
#  Agrega la base persona-año en celdas de antigüedad al inicio del año.
#  Para cada causa h la exposición E_h de un registro es la parte de su
#  tramo en riesgo (t_ini, tau] que cae en el intervalo de elegibilidad
#  de la causa (salida sin JP antes de 25 años, salida con JP desde 20),
#  y la antigüedad representativa t_h es el punto medio de ese tramo.
#  En cada celda c se guardan las salidas D_{c,h}, la exposición E_{c,h}
#  y la antigüedad media ponderada por exposición; la verosimilitud de
#  Poisson depende de los datos solo a través de (D_{c,h}, E_{c,h}).
#  Salidas: salidas/celdas.rds, salidas/celdas_empresa.rds
# =====================================================================
source(file.path(DIR_TESIS, "R", "00_configuracion.R"), encoding = "UTF-8")
base <- readRDS(file.path(DIR_SALIDA, "base_riesgo.rds"))

source(file.path(DIR_TESIS, "R", "funciones_modelo.R"), encoding = "UTF-8")
# celdas_causa(): ver funciones_modelo.R
celdas <- celdas_causa(base)
print(as.data.frame(celdas %>% group_by(h) %>% summarise(E = sum(E), D = sum(D))))
saveRDS(celdas, file.path(DIR_SALIDA, "celdas.rds"))
guardar_csv(celdas, "02_celdas_antiguedad.csv")

# Conciliación: la exposición de la muerte en las celdas debe coincidir
# con la total salvo los registros de más de 45 años de servicio
con <- read_csv(file.path(DIR_SALIDA, "01_conciliacion_exposicion.csv"), show_col_types = FALSE)
con$valor[4] <- sum(celdas$E[celdas$h == 3])
guardar_csv(con, "01_conciliacion_exposicion.csv")

# Celdas por empresa (para medir la heterogeneidad entre empresas)
celdas_emp <- celdas_causa(base, "empresa_ruc") %>%
  filter(h == 1) %>% mutate(emp = factor(empresa_ruc))
saveRDS(celdas_emp, file.path(DIR_SALIDA, "celdas_empresa.rds"))

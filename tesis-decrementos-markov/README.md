# Decrementos múltiples en tablas de actividad para beneficios posempleo utilizando cadenas de Markov

Código en R del trabajo de fin de carrera de Gustavo Perla (Ingeniería en
Matemáticas Aplicadas y Computación, USFQ).

## Datos

Los datos son estudios actuariales de empresas ecuatorianas (2018–2025) con
información de trabajadores y **no se incluyen en este repositorio** por
confidencialidad. Para reproducir los resultados se necesitan dos archivos en
`datos/` con las columnas `persona_id_anon`, `empresa_ruc`, `anio_valoracion`,
`fecha_ingreso_jubilacion`, `ts_jubilacion`, `tipo`, `edad` y `ciiu`:

- `estudios_actuariales_500_empresas_2018_2025.parquet` (estimación)
- `estudios_actuariales_150_nuevas_empresas_2018_2025.parquet` (validación)

## Estructura

```
R/         programas; main.R ejecuta todo el flujo
salidas/   resultados agregados (.csv), figuras (.pdf) y sessionInfo.txt
datos/     vacío; aquí se colocan las bases (excluidas por .gitignore)
```

`salidas/` contiene solo resultados agregados por antigüedad, edad, año o
sección CIIU. Los objetos intermedios `.rds` no se publican porque algunos
contienen registros individuales; se regeneran al ejecutar `main.R`.

## Ejecución

```r
setwd("ruta/al/repositorio")
source("R/main.R", encoding = "UTF-8")
```

Paquetes: dplyr, tidyr, readr, mgcv, survival, deSolve, expm, ggplot2,
gridExtra (y arrow o nanoparquet para leer parquet). Versiones en
`salidas/sessionInfo.txt`.

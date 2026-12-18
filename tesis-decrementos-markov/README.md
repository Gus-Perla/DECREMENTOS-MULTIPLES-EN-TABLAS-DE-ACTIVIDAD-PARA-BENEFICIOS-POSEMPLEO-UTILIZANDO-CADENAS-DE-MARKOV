# Decrementos múltiples en tablas de actividad para beneficios posempleo utilizando cadenas de Markov

Código en R del trabajo de fin de carrera de **Gustavo Perla** (Ingeniería en
Matemáticas Aplicadas y Computación, Universidad San Francisco de Quito USFQ,
2026). Tutor: Diego Morales Navarrete, PhD.

El trabajo modela la permanencia de los trabajadores en una empresa como una
cadena de Markov en tiempo continuo cuyo reloj es el tiempo de servicio, con
cuatro estados: activo, salida sin derecho a jubilación patronal (JP), salida
con JP y muerte. Las intensidades por causa se estiman por verosimilitud de
Poisson con exposición, se gradúan con modelos aditivos generalizados (`mgcv`)
y se transforman, con la ecuación de Kolmogorov, en una tabla anual de
decrementos y una tabla de actividad. El modelo se valida fuera de muestra con
un grupo independiente de empresas y se compara con la conversión
unidecremental, con una rotación fija de 11.8 % y con tablas por sección CIIU.

> **Los datos no están en este repositorio.** Son estudios actuariales de
> empresas ecuatorianas con información de trabajadores y son confidenciales.
> Para comprobar que el código funciona se incluye un generador de **datos
> sintéticos** con la misma estructura (ver [Reproducir sin los datos
> reales](#1-reproducir-sin-los-datos-reales-datos-sintéticos)).

---

## Contenido

```
.
├── R/
│   ├── main.R                        ejecuta todo el flujo en orden
│   ├── 00_configuracion.R            paquetes, rutas, constantes y escenario base
│   ├── funciones_datos.R             lectura, depuración, estados y exposición
│   ├── funciones_markov.R            ecuación de Kolmogorov y tablas de decrementos
│   ├── funciones_modelo.R            celdas, modelos aditivos e intensidades
│   ├── funciones_aj.R                estimador de Aalen-Johansen
│   ├── 01_preparacion_datos.R … 10_figuras_adicionales.R   pasos del flujo
│   └── generar_datos_sinteticos.R    bases simuladas para probar el flujo
├── salidas/          resultados de la tesis (solo agregados): .csv, figuras .pdf, sessionInfo.txt
├── datos/            vacío: aquí van las bases reales (no se suben, ver .gitignore)
├── LICENSE
└── README.md
```

Al ejecutar el código se crean además:

| Carpeta | Contenido | ¿Se sube a GitHub? |
|---|---|---|
| `salidas/*.rds` | objetos intermedios; algunos contienen registros individuales | No (`.gitignore`) |
| `latex/` | tablas en LaTeX para el documento de la tesis | No (`.gitignore`) |
| `datos_sinteticos/` | bases simuladas | No (se regeneran) |
| `salidas_sinteticas/` | resultados con las bases simuladas | No (se regeneran) |

---

## Requisitos

- **R ≥ 4.3** (probado con R 4.3.3 en Ubuntu 24.04; versiones exactas en
  `salidas/sessionInfo.txt`).
- Paquetes de CRAN: `dplyr`, `tidyr`, `readr`, `mgcv`, `survival`,
  `deSolve`, `expm`, `ggplot2`, `gridExtra`. Si falta alguno,
  `00_configuracion.R` lo instala automáticamente.
- Opcional: `arrow`, solo si las bases están en formato `.parquet`. Con
  bases en `.csv` o `.csv.gz` no hace falta.

```r
install.packages(c("dplyr", "tidyr", "readr", "mgcv", "survival", "deSolve",
                   "expm", "ggplot2", "gridExtra"))
install.packages("arrow")   # opcional
```

---

## 1. Reproducir sin los datos reales (datos sintéticos)

Desde la carpeta del repositorio (por ejemplo, abriendo R o RStudio en ella):

```r
setwd("ruta/al/repositorio")                        # si no está ya ahí
source("R/generar_datos_sinteticos.R", encoding = "UTF-8")
Sys.setenv(TESIS_SINTETICO = "1")
source("R/main.R", encoding = "UTF-8")
```

- `generar_datos_sinteticos.R` crea `datos_sinteticos/` con dos bases
  simuladas: 150 empresas para estimar y 48 para validar, de seis secciones
  CIIU, entre 2018 y 2025. Tarda unos segundos.
- Con `TESIS_SINTETICO = "1"` el flujo lee esas bases, escribe todo en
  `salidas_sinteticas/` (no toca `salidas/`) y usa menos réplicas bootstrap.
  En una computadora de dos núcleos tarda unos **3 a 5 minutos**.
- Los datos son **inventados**: los resultados no coinciden con los de la
  tesis. Sirven para comprobar que el código corre y ver qué produce cada
  paso.

Para volver al modo normal en la misma sesión: `Sys.unsetenv("TESIS_SINTETICO")`.

## 2. Reproducir con los datos reales

Quien tenga acceso autorizado a las bases debe colocarlas en `datos/` con
estos nombres (en `.parquet`, `.csv.gz` o `.csv`):

| Archivo | Uso |
|---|---|
| `datos/estudios_actuariales_500_empresas_2018_2025.parquet` | estimación (495 empresas, 273 386 registros) |
| `datos/estudios_actuariales_150_nuevas_empresas_2018_2025.parquet` | validación fuera de muestra (148 empresas, 58 773 registros) |

y ejecutar:

```r
setwd("ruta/al/repositorio")
source("R/main.R", encoding = "UTF-8")
```

Tarda unos **40 minutos** (la mayor parte son los bootstrap: 1 000 réplicas
con el modelo fijo, 200 con reajuste del modelo y 200 para Aalen-Johansen;
se cambian en `00_configuracion.R`). Los resultados quedan en `salidas/` y
deberían coincidir con los publicados en esa carpeta. La semilla es fija
(`SEMILLA <- 2026`).

---

## Diccionario de datos

Cada fila describe a un trabajador en el estudio actuarial de una empresa en
un año de valoración (corte al 31 de diciembre). Un mismo trabajador aparece
en varios años de la misma empresa. Se usan estas columnas; las demás se
ignoran.

| Columna | Tipo | Descripción | Obligatoria |
|---|---|---|---|
| `persona_id_anon` | texto | identificador anónimo del trabajador; el mismo en todos los años de la misma empresa | sí |
| `empresa_ruc` | texto | identificador de la empresa (RUC de 13 dígitos) | sí |
| `anio_valoracion` | entero | año del estudio actuarial (2018–2025) | sí |
| `fecha_ingreso_jubilacion` | fecha `AAAA-MM-DD` | fecha de ingreso que cuenta para la jubilación patronal | sí (puede faltar en algunas filas) |
| `ts_jubilacion` | número | tiempo de servicio para jubilación al 31/12 del año, en años con decimales; un 0 con fecha de ingreso anterior se trata como dato faltante | sí |
| `tipo` | entero | situación del trabajador en el estudio (tabla siguiente) | sí |
| `edad` | número | edad al 31/12, en años | para la validación por edad (`08`) |
| `ciiu` | texto | código CIIU de la empresa; se usa la primera letra (sección) | para las tablas por actividad (`07`, `08`, `10`) |

Códigos de `tipo` y cómo los usa el modelo:

| Código | Significado | Uso en el modelo |
|---|---|---|
| 2, 3, 4 | activo (25 años o más; de 10 a 25; menos de 10) | en riesgo; permanece si sigue activo al 31/12 |
| −1 | traspaso entrante | en riesgo como activo |
| 5 | salido en el periodo | salida sin JP antes de 25 años; con JP desde 25 |
| 6 | fallecido en el periodo | muerte |
| 7 | finiquito en el periodo | como el 5, pero da JP desde 20 años |
| 0, 1 | jubilado pendiente / pensionista | salida con JP solo si el registro anterior es de activo del año anterior |
| 8 | salida de periodo anterior | como el 5, solo si el registro anterior es de activo del año anterior |
| 11 | traspaso saliente | censura |
| −5 | indefinido | se excluye |

Las reglas completas (enlaces entre años, causas ambiguas, exposición) están
en `R/funciones_datos.R` y en el capítulo 4 de la tesis.

---

## Qué hace cada paso

| Script | Hace | Principales salidas |
|---|---|---|
| `01_preparacion_datos.R` | depura la base, asigna estados y calcula la exposición | `01_auditoria.csv`, `01_tasas_brutas_antiguedad.csv`, `base_riesgo.rds`* |
| `02_ocurrencia_exposicion.R` | agrega salidas y exposición por celda de antigüedad | `02_celdas_antiguedad.csv`, `celdas.rds` |
| `03_ajuste_gam.R` | gradúa las intensidades con GAM cuasi-Poisson; heterogeneidad entre empresas | `03_intensidades_graduadas.csv`, `modelos_gam.rds`, `celdas_empresa.rds`* |
| `04_kolmogorov_tabla.R` | probabilidades anuales, tablas de decrementos y de actividad, verificación numérica | `04_tabla_transiciones.csv`, `04_tabla_qx_*.csv`, `04_tabla_actividad.csv` |
| `05_aalen_johansen.R` | contraste no paramétrico con bootstrap por empresa | `05_aalen_johansen_vs_gam.csv` |
| `06_sensibilidad.R` | repite todo bajo supuestos alternativos | `06_sensibilidad.csv` |
| `07_ciiu.R` | tablas por sección y por grupo CIIU | `ciiu/*.csv`, `modelos_ciiu.rds` |
| `08_validacion.R` | validación fuera de muestra: A/E, Pearson, Brier, log, bootstrap | `validacion/*.csv`, `validacion/validacion.rds`* |
| `09_tablas_latex.R` | escribe las tablas del documento | `latex/*.tex` |
| `10_figuras_adicionales.R` | cuasi-Poisson vs Poisson, secciones S/J/D, tabla resumida | `10_*.csv`, figuras |

Las figuras quedan en `salidas/figuras/`. Los archivos marcados con * tienen
registros individuales o identificadores de empresa y nunca deben publicarse.

---

## Cita

Perla, G. (2026). *Decrementos múltiples en tablas de actividad para
beneficios posempleo utilizando cadenas de Markov* [Trabajo de fin de carrera,
Universidad San Francisco de Quito USFQ].

## Licencia

El código se publica bajo la licencia MIT (archivo `LICENSE`). Los datos no
forman parte del repositorio.

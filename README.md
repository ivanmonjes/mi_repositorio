# ¿Qué tipo de cambio miran los precios?
### Pass-through del dólar oficial y del contado con liquidación en Argentina, 2017–2026

Iván Maximiliano Monjes · Proyecto final de Macroeconomía III, Maestría en Economía (UCEMA), primavera 2026.

El trabajo estima cuánto de una depreciación del peso se traslada a los precios al consumidor en cuatro regímenes cambiarios (sin cepo, cepo, crawl y blend, bandas) y compara el tipo de cambio oficial con un CCL construido a partir de ADRs. El paper está en `paper/Monjes_Proyecto_Final_MacroIII.pdf`.

## Cómo replicar

1. Abrir R (o RStudio) con el directorio de trabajo en la carpeta raíz del repositorio.
2. Correr `source("code/00_run_all.R")`. Instala los paquetes que falten y genera todo `data/clean`, `output/tablas` y `output/figuras`.
3. Compilar `paper/paper.tex` con pdflatex para obtener el PDF.

Probado con R 4.4.

## Estructura

| Carpeta / archivo | Contenido |
|---|---|
| `code/01_ccl_yahoo.R` | CCL diario = precio local × ratio / precio del ADR, mediana de Galicia, YPF y Pampa, con filtro de outliers. Incluye `bajar_yahoo()` para volver a descargar los precios. |
| `code/02_ipc_tc.R` | Base mensual: IPC (nivel general, núcleo, regulados, estacionales, bienes, servicios), oficial A3500 y CCL. |
| `code/03_estimacion.R` | Pass-through por régimen, oficial vs. CCL en la misma regresión, componentes, robustez y ventanas móviles. |
| `data/raw/` | Datos originales tal como se descargaron (16/11/2026). |
| `data/clean/` | Series procesadas que generan los scripts. |
| `output/` | Tablas en LaTeX/CSV y figuras en PDF/PNG. |
| `paper/` | Fuente LaTeX y PDF del paper. |

## Datos

| Archivo | Fuente | Descarga |
|---|---|---|
| `data/raw/indec_serie_ipc_divisiones.csv` | INDEC, IPC base dic-2016, total nacional y regiones | https://www.indec.gob.ar/ftp/cuadros/economia/serie_ipc_divisiones.csv |
| `data/raw/indec_serie_ipc_aperturas.csv`, `indec_sh_ipc_aperturas.xls`, `indec_ponderadores_ipc.xls` | INDEC, aperturas regionales y ponderadores (no se usan en las estimaciones) | sección IPC del sitio del INDEC |
| `data/raw/bcra_com3500.xls` | BCRA, tipo de cambio de referencia Com. A 3500, diario | https://www.bcra.gob.ar/archivos/Pdfs/PublicacionesEstadisticas/com3500.xls |
| `data/raw/yahoo_precios_ccl.csv` | Yahoo Finance, cierres diarios de GGAL, GGAL.BA, YPF, YPFD.BA, PAM y PAMP.BA desde el 04/01/2016 | endpoint `query1.finance.yahoo.com/v8/finance/chart/` |

Ratios ADR / acción local: Galicia 10, YPF 10 (por el split 10:1 de la acción local de agosto de 2026, que Yahoo ajusta hacia atrás) y Pampa 25.

La validación contra el CCL de Bloomberg (Apéndice A del paper) usa datos con licencia que **no** están en el repositorio. Si el archivo `data/privado/bbg_ccl_oficial_diario.csv` no existe, los scripts simplemente saltean esa parte.

## Uso de IA

El trabajo se hizo con la asistencia de Claude (Anthropic) para descargar y ordenar los datos, escribir y depurar el código, y revisar la redacción. Las decisiones de diseño e interpretación son del autor.

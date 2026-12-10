# =============================================================================
# Proyecto Final - Macroeconomia III (UCEMA, 2026) - Ivan Monjes
# 00_run_all.R: reproduce todos los resultados del paper.
# Correr con el directorio de trabajo en la carpeta raiz del repositorio.
# Paquetes: dplyr, tidyr, readr, readxl, ggplot2, zoo, sandwich, lmtest, jsonlite
# =============================================================================
paquetes <- c("dplyr", "tidyr", "readr", "readxl", "ggplot2", "zoo", "sandwich", "lmtest", "jsonlite")
faltan <- paquetes[!paquetes %in% rownames(installed.packages())]
if (length(faltan) > 0) install.packages(faltan)

source("code/01_ccl_yahoo.R")   # CCL diario y mensual
source("code/02_ipc_tc.R")      # base mensual IPC + oficial + CCL
source("code/03_estimacion.R")  # tablas (output/tablas) y figuras (output/figuras)
cat("\nListo. Para el PDF: compilar paper/paper.tex con pdflatex.\n")

# =============================================================================
# Proyecto Final - Macroeconomia III (UCEMA, 2026) - Ivan Monjes
# 02_ipc_tc.R: arma la base mensual con IPC (INDEC), tipo de cambio oficial
# (BCRA, Com. A 3500) y CCL (salida de 01_ccl_yahoo.R).
#
# Fuentes (descargadas el 16/11/2026):
#  - INDEC, IPC base dic-2016, total nacional: serie_ipc_divisiones.csv
#    https://www.indec.gob.ar/ftp/cuadros/economia/serie_ipc_divisiones.csv
#  - BCRA, Tipo de Cambio de Referencia Com. A 3500 (diario):
#    https://www.bcra.gob.ar/archivos/Pdfs/PublicacionesEstadisticas/com3500.xls
# =============================================================================

suppressMessages({
  library(dplyr); library(tidyr); library(readr); library(readxl); library(ggplot2)
})

# ---- 1. IPC nacional: nivel general, categorias y bienes/servicios -------------
ipc_raw <- read_delim("data/raw/indec_serie_ipc_divisiones.csv", delim = ";",
                      locale = locale(encoding = "latin1", decimal_mark = ","),
                      col_types = cols(.default = "c"))

nombres <- c("0" = "ipc_ng", "Núcleo" = "ipc_nucleo", "Regulados" = "ipc_regulados",
             "Estacional" = "ipc_estacional", "B" = "ipc_bienes", "S" = "ipc_servicios")

ipc <- ipc_raw %>%
  filter(Region == "Nacional", Codigo %in% names(nombres)) %>%
  mutate(serie  = nombres[Codigo],
         mes    = as.Date(paste0(Periodo, "01"), "%Y%m%d"),
         indice = parse_number(Indice_IPC, locale = locale(decimal_mark = ","))) %>%
  select(mes, serie, indice) %>%
  pivot_wider(names_from = serie, values_from = indice) %>%
  arrange(mes)

# ---- 2. Tipo de cambio oficial A3500: promedio mensual -------------------------
# (los avisos de readxl vienen de las celdas de titulo del archivo y se ignoran)
a3500 <- suppressWarnings(read_excel("data/raw/bcra_com3500.xls", skip = 3, col_names = FALSE,
                    col_types = c("numeric", "numeric", "skip", "skip"))) %>%
  setNames(c("fecha", "oficial")) %>%
  filter(!is.na(fecha), !is.na(oficial)) %>%
  mutate(fecha = as.Date(fecha, origin = "1899-12-30"))
write_csv(a3500, "data/clean/oficial_diario.csv")

oficial_mensual <- a3500 %>%
  mutate(mes = as.Date(format(fecha, "%Y-%m-01"))) %>%
  group_by(mes) %>% summarise(oficial = mean(oficial), .groups = "drop")

# ---- 3. Base mensual -------------------------------------------------------------
ccl_mensual <- read_csv("data/clean/ccl_mensual.csv", show_col_types = FALSE) %>%
  select(mes, ccl)

base <- ipc %>%
  left_join(oficial_mensual, by = "mes") %>%
  left_join(ccl_mensual, by = "mes") %>%
  mutate(brecha = ccl / oficial - 1,
         across(c(starts_with("ipc_"), oficial, ccl),
                ~ 100 * (log(.x) - log(lag(.x))), .names = "d_{.col}"))

write_csv(base, "data/clean/base_mensual.csv")

cat("Base mensual:", format(min(base$mes)), "a", format(max(base$mes)), "|",
    nrow(base), "meses\n")
cat("Faltantes por variable:\n"); print(colSums(is.na(base)))
cat("\nBrecha CCL/oficial promedio por anio (%):\n")
print(base %>% mutate(anio = format(mes, "%Y")) %>% group_by(anio) %>%
        summarise(brecha = round(100 * mean(brecha, na.rm = TRUE), 1),
                  infl_mensual = round(mean(d_ipc_ng, na.rm = TRUE), 2),
                  dep_oficial  = round(mean(d_oficial, na.rm = TRUE), 2),
                  dep_ccl      = round(mean(d_ccl, na.rm = TRUE), 2)) %>%
        as.data.frame())

# ---- 4. Validacion del CCL contra Bloomberg (solo local) --------------------------
# data/privado/ no se sube a GitHub (ver .gitignore)
f_bbg <- "data/privado/bbg_ccl_oficial_diario.csv"
if (file.exists(f_bbg)) {
  bbg <- read_csv(f_bbg, show_col_types = FALSE) %>%
    mutate(mes = as.Date(format(as.Date(date), "%Y-%m-01"))) %>%
    group_by(mes) %>% summarise(ccl_bbg = mean(ccl), .groups = "drop")
  comp <- base %>% select(mes, ccl, d_ccl) %>% inner_join(bbg, by = "mes") %>%
    mutate(d_bbg = 100 * (log(ccl_bbg) - lag(log(ccl_bbg)))) %>% filter(!is.na(d_bbg), !is.na(d_ccl))
  cat("\nValidacion contra Bloomberg (.AREQIMP), variaciones mensuales:\n")
  cat("  meses:", nrow(comp), "| correlacion:", round(cor(comp$d_ccl, comp$d_bbg), 3),
      "| desvio de la diferencia (p.p.):", round(sd(comp$d_ccl - comp$d_bbg), 2), "\n")
  cat("  Ratio de niveles Bloomberg / Yahoo por anio:\n")
  print(comp %>% mutate(anio = format(mes, "%Y")) %>% group_by(anio) %>%
          summarise(ratio = round(median(ccl_bbg / ccl), 3)) %>% as.data.frame())
}

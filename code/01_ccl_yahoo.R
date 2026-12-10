# =============================================================================
# Proyecto Final - Macroeconomia III (UCEMA, 2026) - Ivan Monjes
# 01_ccl_yahoo.R: construye el dolar contado con liquidacion (CCL) diario y
# mensual a partir de ADRs argentinos y sus acciones locales.
#
#   CCL_t = precio local (ARS) * ratio ADR / precio ADR (USD)
#
# Fuente: Yahoo Finance, endpoint v8/finance/chart, cierres diarios desde el
# 04/01/2016. Los cierres de Yahoo vienen ajustados por splits (no por
# dividendos), asi que el ratio vigente sirve para toda la muestra.
# Archivo de entrada: data/raw/yahoo_precios_ccl.csv (ticker, fecha, precio,
# volumen), descargado el 16/11/2026. La funcion bajar_yahoo() de abajo permite
# volver a bajarlo desde R.
#
# Correr con el directorio de trabajo en la carpeta raiz del proyecto.
# =============================================================================

suppressMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2); library(zoo)
})
dir.create("data/clean", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figuras", recursive = TRUE, showWarnings = FALSE)

# ---- 0. (Opcional) volver a bajar los datos de Yahoo -------------------------
bajar_yahoo <- function(tickers, desde = as.Date("2016-01-01"),
                        archivo = "data/raw/yahoo_precios_ccl.csv") {
  p1 <- as.numeric(as.POSIXct(desde)); p2 <- as.numeric(Sys.time())
  out <- lapply(tickers, function(tk) {
    url <- sprintf(paste0("https://query1.finance.yahoo.com/v8/finance/chart/%s",
                          "?period1=%.0f&period2=%.0f&interval=1d"),
                   utils::URLencode(tk, reserved = TRUE), p1, p2)
    j <- jsonlite::fromJSON(url)$chart$result
    q <- j$indicators$quote[[1]]
    tibble(ticker = tk,
           fecha  = as.Date(as.POSIXct(j$timestamp[[1]] + j$meta$gmtoffset,
                                       origin = "1970-01-01", tz = "UTC")),
           precio = unlist(q$close), volumen = unlist(q$volume)) %>%
      filter(!is.na(precio))
  })
  write_csv(bind_rows(out), archivo)
}
# bajar_yahoo(c("GGAL","GGAL.BA","YPF","YPFD.BA","PAM","PAMP.BA"))

# ---- 1. Pares ADR / accion local ---------------------------------------------
# ratio = acciones locales por ADR, vigente a nov-2026. YPF paso de 1 a 10
# con el split 10:1 de la accion local de agosto de 2026 (Yahoo ajusta la serie
# local hacia atras, por eso se usa 10 en toda la muestra).
pares <- tribble(
  ~empresa,  ~local,     ~adr,   ~ratio,
  "Galicia", "GGAL.BA",  "GGAL", 10,
  "YPF",     "YPFD.BA",  "YPF",  10,
  "Pampa",   "PAMP.BA",  "PAM",  25
)

precios <- read_csv("data/raw/yahoo_precios_ccl.csv", show_col_types = FALSE)

# ---- 2. CCL por par ------------------------------------------------------------
ccl_par <- lapply(seq_len(nrow(pares)), function(i) {
  p <- pares[i, ]
  inner_join(precios %>% filter(ticker == p$local) %>%
               select(fecha, p_local = precio, v_local = volumen),
             precios %>% filter(ticker == p$adr) %>%
               select(fecha, p_adr = precio, v_adr = volumen),
             by = "fecha") %>%
    # se descartan dias sin operaciones en alguna de las dos plazas
    filter(p_local > 0, p_adr > 0, v_local > 0, v_adr > 0) %>%
    mutate(empresa = p$empresa, ccl = p_local * p$ratio / p_adr)
}) %>% bind_rows()

# Filtro de outliers: se descarta el dato que se aleja mas de 10% de la
# mediana movil de 11 dias de su propio par
ccl_par <- ccl_par %>%
  arrange(empresa, fecha) %>%
  group_by(empresa) %>%
  mutate(med_movil = rollmedian(ccl, k = 11, fill = NA, align = "center"),
         outlier   = !is.na(med_movil) & abs(ccl / med_movil - 1) > 0.10) %>%
  ungroup()

cat("Datos descartados por outlier:\n")
print(ccl_par %>% count(empresa, outlier) %>% pivot_wider(names_from = outlier, values_from = n))
ccl_par_ok <- filter(ccl_par, !outlier)

# ---- 3. CCL diario: mediana entre pares ---------------------------------------
ccl_diario <- ccl_par_ok %>%
  group_by(fecha) %>%
  summarise(ccl = median(ccl), n_pares = n(), .groups = "drop")
write_csv(ccl_diario, "data/clean/ccl_diario.csv")

# Consistencia entre pares: desvio mediano de cada par contra el CCL del dia
chequeo <- ccl_par_ok %>%
  left_join(select(ccl_diario, fecha, ccl_med = ccl), by = "fecha") %>%
  mutate(anio = as.integer(format(fecha, "%Y"))) %>%
  group_by(empresa, anio) %>%
  summarise(desvio = round(100 * median(ccl / ccl_med - 1), 2), .groups = "drop") %>%
  pivot_wider(names_from = empresa, values_from = desvio)
cat("\nDesvio mediano de cada par contra el CCL del dia (%, por anio):\n")
print(as.data.frame(chequeo))

# ---- 4. CCL mensual -------------------------------------------------------------
ccl_mensual <- ccl_diario %>%
  mutate(mes = as.Date(format(fecha, "%Y-%m-01"))) %>%
  group_by(mes) %>%
  summarise(ccl = mean(ccl), dias = n(), .groups = "drop")
write_csv(ccl_mensual, "data/clean/ccl_mensual.csv")

# ---- 5. Grafico de control -------------------------------------------------------
g <- ggplot(ccl_par_ok, aes(fecha, ccl, colour = empresa)) +
  geom_line(linewidth = 0.3) + scale_y_log10() +
  labs(x = NULL, y = "ARS por USD (escala log)", colour = NULL,
       title = "CCL implicito por par ADR / accion local") +
  theme_minimal() + theme(legend.position = "bottom")
ggsave("output/figuras/control_ccl_por_par.png", g, width = 8, height = 4.5, dpi = 200)

cat("\nCCL diario:", format(min(ccl_diario$fecha)), "a", format(max(ccl_diario$fecha)),
    "|", nrow(ccl_diario), "dias\n")

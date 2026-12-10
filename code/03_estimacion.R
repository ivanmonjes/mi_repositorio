# =============================================================================
# Proyecto Final - Macroeconomia III (UCEMA, 2026) - Ivan Monjes
# 03_estimacion.R: pass-through del tipo de cambio a precios por regimen
# cambiario, ventanas moviles, comparacion oficial vs CCL y robustez.
#
# Modelo base (para cada regimen r):
#   pi_t = a + sum_{k=0}^{2} b_k * de_{t-k} + g * pi_{t-1} + e_t
# pi = inflacion mensual (100 * dlog IPC), de = depreciacion mensual
# (100 * dlog tipo de cambio, promedio mensual). Pass-through de corto plazo
# (3 meses) = sum b_k ; de largo plazo = sum b_k / (1 - g).
# Errores estandar Newey-West (3 rezagos).
# =============================================================================

suppressMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(sandwich); library(lmtest); library(zoo)
})
dir.create("output/tablas", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figuras", recursive = TRUE, showWarnings = FALSE)
azul <- "#002060"; naranja <- "#C55A11"; gris <- "grey45"

# ---- 1. Datos -------------------------------------------------------------------
mensual <- function(f, var) {
  read_csv(f, show_col_types = FALSE) %>%
    mutate(mes = as.Date(format(fecha, "%Y-%m-01"))) %>%
    group_by(mes) %>% summarise(!!var := mean(.data[[var]]), .groups = "drop")
}
tc <- full_join(mensual("data/clean/oficial_diario.csv", "oficial"),
                mensual("data/clean/ccl_diario.csv", "ccl"), by = "mes") %>%
  filter(mes >= as.Date("2016-01-01")) %>% arrange(mes) %>%
  mutate(d_oficial = 100 * (log(oficial) - lag(log(oficial))),
         d_ccl     = 100 * (log(ccl) - lag(log(ccl))),
         brecha    = 100 * (ccl / oficial - 1))

ipc <- read_csv("data/clean/base_mensual.csv", show_col_types = FALSE) %>%
  select(mes, starts_with("ipc_"))
ipc_d <- ipc %>% arrange(mes) %>%
  mutate(across(starts_with("ipc_"), ~ 100 * (log(.x) - lag(log(.x))),
                .names = "pi_{sub('ipc_', '', .col)}")) %>%
  select(mes, starts_with("pi_"))

niveles_reg <- c("Sin cepo", "Cepo", "Crawl y blend", "Bandas")
d <- tc %>% left_join(ipc_d, by = "mes") %>% arrange(mes) %>%
  mutate(across(c(d_oficial, d_ccl), list(l1 = ~ lag(.x, 1), l2 = ~ lag(.x, 2))),
         across(starts_with("pi_"), ~ lag(.x), .names = "{.col}_l1"),
         regimen = case_when(mes <  as.Date("2019-09-01") ~ "Sin cepo",
                             mes <  as.Date("2023-12-01") ~ "Cepo",
                             mes <  as.Date("2025-04-01") ~ "Crawl y blend",
                             TRUE ~ "Bandas"),
         regimen = factor(regimen, levels = niveles_reg)) %>%
  filter(mes >= as.Date("2017-01-01"), !is.na(pi_ng))
write_csv(d, "data/clean/base_estimacion.csv")

# ---- 2. Funciones -----------------------------------------------------------------
# Estima el modelo y devuelve pass-through de corto y largo plazo con sus errores
estimar_pt <- function(datos, y = "pi_ng", x = "d_oficial", rezago_y = TRUE, nlags = 2) {
  xs <- c(x, if (nlags >= 1) paste0(x, "_l", 1:nlags))
  for (k in seq_len(nlags)) if (!paste0(x, "_l", k) %in% names(datos))
    datos[[paste0(x, "_l", k)]] <- dplyr::lag(datos[[x]], k)
  regs <- c(xs, if (rezago_y) paste0(y, "_l1"))
  m <- lm(reformulate(regs, y), data = datos)
  V <- NeweyWest(m, lag = 3, prewhite = FALSE)
  b <- coef(m)
  g_sr <- as.numeric(names(b) %in% xs)
  sr <- sum(b[xs]); se_sr <- sqrt(drop(t(g_sr) %*% V %*% g_sr))
  if (rezago_y) {
    gam <- b[paste0(y, "_l1")]
    lr <- sr / (1 - gam)
    grad <- ifelse(names(b) %in% xs, 1 / (1 - gam), 0)
    grad[names(b) == paste0(y, "_l1")] <- sr / (1 - gam)^2
    se_lr <- sqrt(drop(t(grad) %*% V %*% grad))
  } else { gam <- NA; lr <- NA; se_lr <- NA }
  tibble(n = nobs(m), sr = sr, se_sr = se_sr, lr = unname(lr), se_lr = se_lr,
         inercia = unname(gam), r2 = summary(m)$r.squared)
}
estrellas <- function(b, se) {
  p <- 2 * pnorm(-abs(b / se))
  ifelse(p < 0.01, "^{***}", ifelse(p < 0.05, "^{**}", ifelse(p < 0.1, "^{*}", "")))
}
fmt <- function(b, se) sprintf("$%.2f%s$", b, estrellas(b, se))
fse <- function(se) sprintf("(%.2f)", se)
# coma decimal en las tablas (estilo castellano); en LaTeX se usa el paquete icomma
escribir_tex <- function(lineas, archivo) writeLines(gsub("(\\d)\\.(\\d)", "\\1,\\2", lineas), archivo)

# ---- 3. Estadistica descriptiva por regimen (Tabla 1) ------------------------------
desc <- d %>% group_by(regimen) %>%
  summarise(desde = format(min(mes), "%m/%Y"), hasta = format(max(mes), "%m/%Y"), n = n(),
            infl = mean(pi_ng), dep_of = mean(d_oficial), dep_ccl = mean(d_ccl),
            brecha = mean(brecha), sd_of = sd(d_oficial), sd_ccl = sd(d_ccl), .groups = "drop")
write_csv(desc, "output/tablas/t1_descriptiva.csv")
t1 <- c("\\begin{tabular}{lcccccc}", "\\toprule",
        "Régimen & Período & Meses & Inflación & Dep. oficial & Dep. CCL & Brecha \\\\",
        " & & & (\\% mensual) & (\\% mensual) & (\\% mensual) & (\\%) \\\\", "\\midrule",
        sprintf("%s & %s--%s & %d & %.2f & %.2f & %.2f & %.1f \\\\", desc$regimen, desc$desde,
                desc$hasta, desc$n, desc$infl, desc$dep_of, desc$dep_ccl, desc$brecha),
        "\\bottomrule", "\\end{tabular}")
escribir_tex(t1, "output/tablas/t1_descriptiva.tex")

# ---- 4. Pass-through por regimen (Tabla 2) -----------------------------------------
res <- expand_grid(regimen = niveles_reg, y = c("pi_ng", "pi_nucleo"),
                   x = c("d_oficial", "d_ccl")) %>%
  rowwise() %>%
  mutate(est = list(estimar_pt(d[d$regimen == regimen, ], y, x))) %>%
  unnest(est) %>% ungroup()
write_csv(res, "output/tablas/t2_pt_regimen.csv")

fila <- function(yy, xx, campo) {
  r <- res %>% filter(y == yy, x == xx) %>% arrange(factor(regimen, levels = niveles_reg))
  if (campo == "sr") c(paste(fmt(r$sr, r$se_sr), collapse = " & "), paste(fse(r$se_sr), collapse = " & "))
  else c(paste(fmt(r$lr, r$se_lr), collapse = " & "), paste(fse(r$se_lr), collapse = " & "))
}
bloque <- function(yy, titulo) {
  out <- c(sprintf("\\multicolumn{5}{l}{\\textit{%s}} \\\\", titulo))
  for (xx in c("d_oficial", "d_ccl")) for (cc in c("sr", "lr")) {
    lab <- paste0(ifelse(xx == "d_oficial", "Oficial", "CCL"), ", ",
                  ifelse(cc == "sr", "corto plazo", "largo plazo"))
    f <- fila(yy, xx, cc)
    out <- c(out, sprintf("\\quad %s & %s \\\\", lab, f[1]), sprintf(" & %s \\\\", f[2]))
  }
  out
}
nn <- res %>% filter(y == "pi_ng", x == "d_oficial") %>% arrange(factor(regimen, levels = niveles_reg))
t2 <- c("\\begin{tabular}{lcccc}", "\\toprule",
        paste0(" & ", paste(niveles_reg, collapse = " & "), " \\\\"), "\\midrule",
        bloque("pi_ng", "A. IPC nivel general"), "\\midrule",
        bloque("pi_nucleo", "B. IPC núcleo"), "\\midrule",
        paste0("Observaciones & ", paste(nn$n, collapse = " & "), " \\\\"),
        "\\bottomrule", "\\end{tabular}")
escribir_tex(t2, "output/tablas/t2_pt_regimen.tex")

# ---- 5. Oficial contra CCL en la misma regresion (Tabla 3) -------------------------
carrera <- function(datos) {
  m <- lm(pi_ng ~ d_oficial + d_oficial_l1 + d_oficial_l2 + d_ccl + d_ccl_l1 + d_ccl_l2 + pi_ng_l1, datos)
  V <- NeweyWest(m, lag = 3, prewhite = FALSE); b <- coef(m)
  go <- as.numeric(names(b) %in% c("d_oficial", "d_oficial_l1", "d_oficial_l2"))
  gc <- as.numeric(names(b) %in% c("d_ccl", "d_ccl_l1", "d_ccl_l2"))
  tibble(n = nobs(m), of = sum(b * go), se_of = sqrt(drop(t(go) %*% V %*% go)),
         cc = sum(b * gc), se_cc = sqrt(drop(t(gc) %*% V %*% gc)), r2 = summary(m)$r.squared)
}
hr <- bind_rows(
  carrera(filter(d, regimen == "Cepo")) %>% mutate(muestra = "Cepo"),
  carrera(filter(d, regimen == "Crawl y blend")) %>% mutate(muestra = "Crawl y blend"),
  carrera(filter(d, regimen %in% c("Cepo", "Crawl y blend"))) %>% mutate(muestra = "Cepo + crawl y blend"),
  carrera(d) %>% mutate(muestra = "Muestra completa"))
write_csv(hr, "output/tablas/t3_oficial_vs_ccl.csv")
t3 <- c("\\begin{tabular}{lcccc}", "\\toprule",
        paste0(" & ", paste(hr$muestra, collapse = " & "), " \\\\"), "\\midrule",
        paste0("Oficial ($\\sum_k \\beta_k$) & ", paste(fmt(hr$of, hr$se_of), collapse = " & "), " \\\\"),
        paste0(" & ", paste(fse(hr$se_of), collapse = " & "), " \\\\"),
        paste0("CCL ($\\sum_k \\delta_k$) & ", paste(fmt(hr$cc, hr$se_cc), collapse = " & "), " \\\\"),
        paste0(" & ", paste(fse(hr$se_cc), collapse = " & "), " \\\\"), "\\midrule",
        paste0("Observaciones & ", paste(hr$n, collapse = " & "), " \\\\"),
        paste0("$R^2$ & ", paste(sprintf("%.2f", hr$r2), collapse = " & "), " \\\\"),
        "\\bottomrule", "\\end{tabular}")
escribir_tex(t3, "output/tablas/t3_oficial_vs_ccl.tex")

# ---- 6. Componentes del IPC (Tabla A1) ---------------------------------------------
comp <- expand_grid(regimen = niveles_reg,
                    y = c("pi_nucleo", "pi_regulados", "pi_estacional", "pi_bienes", "pi_servicios")) %>%
  rowwise() %>% mutate(est = list(estimar_pt(d[d$regimen == regimen, ], y, "d_oficial"))) %>%
  unnest(est) %>% ungroup()
write_csv(comp, "output/tablas/ta1_componentes.csv")
etq <- c(pi_nucleo = "Núcleo", pi_regulados = "Regulados", pi_estacional = "Estacionales",
         pi_bienes = "Bienes", pi_servicios = "Servicios")
ta1 <- c("\\begin{tabular}{lcccc}", "\\toprule",
         paste0(" & ", paste(niveles_reg, collapse = " & "), " \\\\"), "\\midrule")
for (yy in names(etq)) {
  r <- comp %>% filter(y == yy) %>% arrange(factor(regimen, levels = niveles_reg))
  ta1 <- c(ta1, sprintf("%s & %s \\\\", etq[yy], paste(fmt(r$sr, r$se_sr), collapse = " & ")),
           sprintf(" & %s \\\\", paste(fse(r$se_sr), collapse = " & ")))
}
escribir_tex(c(ta1, "\\bottomrule", "\\end{tabular}"), "output/tablas/ta1_componentes.tex")

# ---- 7. Robustez (Tabla A2): pass-through de corto plazo al nivel general ------------
rob <- list()
for (xx in c("d_oficial", "d_ccl")) {
  base_r <- res %>% filter(y == "pi_ng", x == xx) %>% select(regimen, sr, se_sr) %>%
    mutate(espec = "Base (3 meses, con inercia)")
  sin_in <- lapply(niveles_reg, function(r) estimar_pt(filter(d, regimen == r), "pi_ng", xx, rezago_y = FALSE) %>%
                     mutate(regimen = r)) %>% bind_rows() %>% select(regimen, sr, se_sr) %>%
    mutate(espec = "Sin inercia")
  # con 16 meses, el regimen de crawl y blend no admite 6 rezagos (8 parametros)
  seis <- lapply(setdiff(niveles_reg, "Crawl y blend"), function(r) estimar_pt(filter(d, regimen == r), "pi_ng", xx, nlags = 5) %>%
                   mutate(regimen = r)) %>% bind_rows() %>% select(regimen, sr, se_sr) %>%
    mutate(espec = "6 meses de rezagos")
  rob[[xx]] <- bind_rows(base_r, sin_in, seis) %>% mutate(x = xx)
}
# CCL de Bloomberg (archivo privado, opcional)
f_bbg <- "data/privado/bbg_ccl_oficial_diario.csv"
if (file.exists(f_bbg)) {
  bbg <- read_csv(f_bbg, show_col_types = FALSE) %>%
    mutate(mes = as.Date(format(as.Date(date), "%Y-%m-01"))) %>%
    group_by(mes) %>% summarise(ccl_bbg = mean(ccl), .groups = "drop") %>%
    mutate(d_bbg = 100 * (log(ccl_bbg) - lag(log(ccl_bbg))))
  d_b <- d %>% left_join(bbg, by = "mes") %>% arrange(mes) %>%
    mutate(d_bbg_l1 = lag(d_bbg), d_bbg_l2 = lag(d_bbg, 2))
  bbg_r <- lapply(niveles_reg, function(r) estimar_pt(filter(d_b, regimen == r), "pi_ng", "d_bbg") %>%
                    mutate(regimen = r)) %>% bind_rows() %>% select(regimen, sr, se_sr) %>%
    mutate(espec = "CCL de Bloomberg", x = "d_ccl")
  comp_bbg <- d_b %>% filter(!is.na(d_bbg)) %>% summarise(cor = cor(d_ccl, d_bbg), sd_dif = sd(d_ccl - d_bbg))
  write_csv(comp_bbg, "output/tablas/validacion_bbg.csv")
} else bbg_r <- NULL
robt <- bind_rows(rob) %>% bind_rows(bbg_r)
write_csv(robt, "output/tablas/ta2_robustez.csv")
specs <- c("Base (3 meses, con inercia)", "Sin inercia", "6 meses de rezagos", "CCL de Bloomberg")
ta2 <- c("\\begin{tabular}{llcccc}", "\\toprule",
         paste0("Tipo de cambio & Especificación & ", paste(niveles_reg, collapse = " & "), " \\\\"), "\\midrule")
for (xx in c("d_oficial", "d_ccl")) {
  for (s in specs) {
    r <- robt %>% filter(x == xx, espec == s)
    if (nrow(r) == 0) next
    v <- sapply(niveles_reg, function(g) { z <- r %>% filter(regimen == g)
      if (nrow(z) == 0) "--" else fmt(z$sr, z$se_sr) })
    e <- sapply(niveles_reg, function(g) { z <- r %>% filter(regimen == g)
      if (nrow(z) == 0) "" else fse(z$se_sr) })
    ta2 <- c(ta2, sprintf("%s & %s & %s \\\\", ifelse(xx == "d_oficial", "Oficial", "CCL"), s, paste(v, collapse = " & ")),
             sprintf(" & & %s \\\\", paste(e, collapse = " & ")))
  }
  if (xx == "d_oficial") ta2 <- c(ta2, "\\midrule")
}
escribir_tex(c(ta2, "\\bottomrule", "\\end{tabular}"), "output/tablas/ta2_robustez.tex")


# ---- 7b. Nivel de la brecha e inflacion futura (Tabla 4) --------------------------
# Durante el cepo: ¿el nivel de la brecha anticipa inflacion y depreciacion del
# oficial en los 12 meses siguientes? Ventanas superpuestas: Newey-West con 12 rezagos.
# Las ventanas hacia adelante pueden entrar en el regimen de crawl y blend.
db <- d %>% arrange(mes) %>%
  mutate(lb        = 100 * log(1 + brecha / 100),
         lb_l1     = lag(lb),
         cum_pi    = cumsum(pi_ng), cum_of = cumsum(d_oficial),
         pi_fut12  = lead(cum_pi, 12) - cum_pi,
         of_fut12  = lead(cum_of, 12) - cum_of,
         pi_pas12  = cum_pi - lag(cum_pi, 12))
dc <- filter(db, regimen == "Cepo")
nw12 <- function(m) sqrt(diag(NeweyWest(m, lag = 12, prewhite = FALSE)))
mods <- list(lm(pi_fut12 ~ lb, dc), lm(pi_fut12 ~ lb + pi_pas12, dc),
             lm(of_fut12 ~ lb, dc), lm(of_fut12 ~ lb + pi_pas12, dc))
t4d <- lapply(seq_along(mods), function(i) { m <- mods[[i]]; se <- nw12(m); b <- coef(m)
  tibble(col = i, b_brecha = b["lb"], se_brecha = se["lb"],
         b_pas = if ("pi_pas12" %in% names(b)) b["pi_pas12"] else NA,
         se_pas = if ("pi_pas12" %in% names(b)) se["pi_pas12"] else NA,
         n = nobs(m), r2 = summary(m)$r.squared) }) %>% bind_rows()
# termino de correccion de error en la ecuacion base (cepo)
m_ecm <- lm(pi_ng ~ d_oficial + d_oficial_l1 + d_oficial_l2 + pi_ng_l1 + lb_l1, filter(db, regimen == "Cepo"))
v_ecm <- NeweyWest(m_ecm, lag = 3, prewhite = FALSE)
ecm <- tibble(b = coef(m_ecm)["lb_l1"], se = sqrt(v_ecm["lb_l1", "lb_l1"]), n = nobs(m_ecm))
write_csv(t4d, "output/tablas/t4_brecha.csv"); write_csv(ecm, "output/tablas/t4_ecm.csv")
celda <- function(b, se) ifelse(is.na(b), "", fmt(b, se)); celda_se <- function(se) ifelse(is.na(se), "", fse(se))
t4 <- c("\\begin{tabular}{lcccc}", "\\toprule",
        " & \\multicolumn{2}{c}{Inflación, 12 meses siguientes} & \\multicolumn{2}{c}{Dep. oficial, 12 meses siguientes} \\\\",
        "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}", " & (1) & (2) & (3) & (4) \\\\", "\\midrule",
        paste0("Brecha (log $\\times$ 100) & ", paste(celda(t4d$b_brecha, t4d$se_brecha), collapse = " & "), " \\\\"),
        paste0(" & ", paste(celda_se(t4d$se_brecha), collapse = " & "), " \\\\"),
        paste0("Inflación 12 meses previos & ", paste(celda(t4d$b_pas, t4d$se_pas), collapse = " & "), " \\\\"),
        paste0(" & ", paste(celda_se(t4d$se_pas), collapse = " & "), " \\\\"), "\\midrule",
        paste0("Observaciones & ", paste(t4d$n, collapse = " & "), " \\\\"),
        paste0("$R^2$ & ", paste(sprintf("%.2f", t4d$r2), collapse = " & "), " \\\\"),
        "\\bottomrule", "\\end{tabular}")
escribir_tex(t4, "output/tablas/t4_brecha.tex")

# Robustez de la Tabla 4: ¿depende el resultado de 2023 o de algun anio en particular?
rob_b <- function(datos, etiqueta) {
  m <- lm(pi_fut12 ~ lb + pi_pas12, datos); se <- nw12(m)
  tibble(muestra = etiqueta, n = nobs(m), b = coef(m)["lb"], se = se["lb"])
}
ta3d <- bind_rows(
  rob_b(dc, "Cepo completo (Tabla 1, col. 2)"),
  rob_b(filter(dc, mes <= as.Date("2022-11-01")), "Sin ventanas que incluyen dic-2023"),
  lapply(2020:2023, function(a) rob_b(filter(dc, format(mes, "%Y") != a), paste("Sin", a))) %>% bind_rows())
write_csv(ta3d, "output/tablas/ta3_brecha_robustez.csv")
ta3 <- c("\\begin{tabular}{lcc}", "\\toprule", "Muestra & Brecha (log $\\times$ 100) & Observaciones \\\\", "\\midrule",
         sprintf("%s & %s %s & %d \\\\", ta3d$muestra, fmt(ta3d$b, ta3d$se), fse(ta3d$se), ta3d$n),
         "\\bottomrule", "\\end{tabular}")
escribir_tex(ta3, "output/tablas/ta3_brecha_robustez.tex")

# ---- 7c. Transables y horizonte del traspaso (comentario del profesor) -------------
# (a) Cepo: oficial vs CCL por componente, por separado y en la misma regresion
comp_c <- lapply(c("pi_ng","pi_nucleo","pi_regulados","pi_estacional","pi_bienes","pi_servicios"), function(yy) {
  dd <- filter(d, regimen == "Cepo")
  o <- estimar_pt(dd, yy, "d_oficial"); cc <- estimar_pt(dd, yy, "d_ccl")
  m <- lm(reformulate(c("d_oficial","d_oficial_l1","d_oficial_l2","d_ccl","d_ccl_l1","d_ccl_l2", paste0(yy,"_l1")), yy), dd)
  V <- NeweyWest(m, lag = 3, prewhite = FALSE); b <- coef(m)
  go <- as.numeric(names(b) %in% c("d_oficial","d_oficial_l1","d_oficial_l2"))
  gc <- as.numeric(names(b) %in% c("d_ccl","d_ccl_l1","d_ccl_l2"))
  tibble(y = yy, of = o$sr, se_of = o$se_sr, ccl = cc$sr, se_ccl = cc$se_sr,
         j_of = sum(b * go), se_j_of = sqrt(drop(t(go) %*% V %*% go)),
         j_ccl = sum(b * gc), se_j_ccl = sqrt(drop(t(gc) %*% V %*% gc)))
}) %>% bind_rows()
write_csv(comp_c, "output/tablas/ta5_cepo_componentes.csv")
etq5 <- c(pi_ng = "Nivel general", pi_nucleo = "Núcleo", pi_regulados = "Regulados",
          pi_estacional = "Estacionales", pi_bienes = "Bienes", pi_servicios = "Servicios")
ta5 <- c("\\begin{tabular}{lcccc}", "\\toprule",
         " & \\multicolumn{2}{c}{Por separado} & \\multicolumn{2}{c}{En la misma regresión} \\\\",
         "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}", " & Oficial & CCL & Oficial & CCL \\\\", "\\midrule")
for (i in seq_len(nrow(comp_c))) { r <- comp_c[i, ]
  ta5 <- c(ta5, sprintf("%s & %s & %s & %s & %s \\\\", etq5[r$y], fmt(r$of, r$se_of), fmt(r$ccl, r$se_ccl), fmt(r$j_of, r$se_j_of), fmt(r$j_ccl, r$se_j_ccl)),
           sprintf(" & %s & %s & %s & %s \\\\", fse(r$se_of), fse(r$se_ccl), fse(r$se_j_of), fse(r$se_j_ccl))) }
escribir_tex(c(ta5, "\\bottomrule", "\\end{tabular}"), "output/tablas/ta5_cepo_componentes.tex")

# (b) Horizonte: traspaso acumulado mes a mes
#   ARDL: multiplicadores dinamicos implicitos de la ecuacion base y meses hasta el 90% del largo plazo
ardl_h <- function(dd, yy, xx, H = 24) {
  b <- coef(lm(reformulate(c(xx, paste0(xx, "_l1"), paste0(xx, "_l2"), paste0(yy, "_l1")), yy), dd))
  be <- b[c(xx, paste0(xx, "_l1"), paste0(xx, "_l2"))]; g <- b[paste0(yy, "_l1")]
  m <- numeric(H + 1); m[1] <- be[1]; m[2] <- be[2] + g * m[1]; m[3] <- be[3] + g * m[2]
  for (j in 4:(H + 1)) m[j] <- g * m[j - 1]
  acum <- cumsum(m); lr <- sum(be) / (1 - g)
  tibble(h = 0:H, ardl = acum, lr = lr, h90 = which(acum >= 0.9 * lr)[1] - 1)
}
#   Proyecciones locales (Jorda): inflacion acumulada t..t+h sobre la depreciacion de t,
#   dividida por la depreciacion acumulada t..t+h (ratio de traspaso). Ventanas dentro del regimen.
lp_ratio <- function(rr, yy, xx, H = 8) {   # mas alla de 8 meses quedan muy pocas ventanas dentro del regimen
  dd <- d %>% mutate(cy = cumsum(.data[[yy]]), cx = cumsum(.data[[xx]]))
  lapply(0:H, function(h) {
    d2 <- dd %>% mutate(fy = lead(cy, h) - lag(cy, 1), fx = lead(cx, h) - lag(cx, 1),
                        rf = lead(as.character(regimen), h)) %>% filter(regimen == rr, rf == rr)
    ctr <- c(xx, paste0(xx, "_l1"), paste0(xx, "_l2"), paste0(yy, "_l1"))
    by <- coef(lm(reformulate(ctr, "fy"), d2))[xx]; bx <- coef(lm(reformulate(ctr, "fx"), d2))[xx]
    tibble(h = h, lp = unname(by / bx), n = nrow(d2))
  }) %>% bind_rows()
}
hor <- expand_grid(regimen = c("Sin cepo", "Cepo"), y = c("pi_ng", "pi_bienes", "pi_servicios"), x = c("d_oficial", "d_ccl")) %>%
  rowwise() %>%
  mutate(a = list(ardl_h(d[d$regimen == regimen, ], y, x)), l = list(lp_ratio(regimen, y, x))) %>% ungroup()
hor_tab <- hor %>% rowwise() %>%
  mutate(lr = a$lr[1], h90 = a$h90[1], lp3 = l$lp[l$h == 3], lp6 = l$lp[l$h == 6], lp8 = l$lp[l$h == 8], n8 = l$n[l$h == 8]) %>%
  ungroup() %>% select(regimen, y, x, lr, h90, lp3, lp6, lp8, n8)
write_csv(hor_tab, "output/tablas/ta6_horizonte.csv")
etq6 <- c(pi_ng = "Nivel general", pi_bienes = "Bienes", pi_servicios = "Servicios")
ta6 <- c("\\begin{tabular}{lllccccc}", "\\toprule",
         " & & & \\multicolumn{2}{c}{ARDL} & \\multicolumn{3}{c}{Proyecciones locales (ratio)} \\\\",
         "\\cmidrule(lr){4-5}\\cmidrule(lr){6-8}",
         "Régimen & IPC & Tipo de cambio & Largo plazo & Meses al 90\\% & 3 meses & 6 meses & 8 meses \\\\", "\\midrule")
for (i in seq_len(nrow(hor_tab))) { r <- hor_tab[i, ]
  ta6 <- c(ta6, sprintf("%s & %s & %s & $%.2f$ & %d & $%.2f$ & $%.2f$ & $%.2f$ \\\\", r$regimen, etq6[r$y],
                        ifelse(r$x == "d_oficial", "Oficial", "CCL"), r$lr, as.integer(r$h90), r$lp3, r$lp6, r$lp8))
  if (i == 6) ta6 <- c(ta6, "\\midrule") }
escribir_tex(c(ta6, "\\bottomrule", "\\end{tabular}"), "output/tablas/ta6_horizonte.tex")


# ---- 8. Ventanas moviles de 24 meses --------------------------------------------------
ventana <- 24
fechas <- d$mes[ventana:nrow(d)]
movil <- lapply(seq_along(fechas), function(i) {
  sub <- d[i:(i + ventana - 1), ]
  bind_rows(estimar_pt(sub, "pi_ng", "d_oficial") %>% mutate(x = "Oficial"),
            estimar_pt(sub, "pi_ng", "d_ccl") %>% mutate(x = "CCL")) %>%
    mutate(mes = max(sub$mes))
}) %>% bind_rows()
write_csv(movil, "output/tablas/pt_movil_24m.csv")

# ---- 9. Figuras -------------------------------------------------------------------------
cortes <- as.Date(c("2019-09-01", "2023-12-01", "2025-04-01"))
bandas_reg <- tibble(ini = as.Date(c("2017-01-01", "2019-09-01", "2023-12-01", "2025-04-01")),
                     fin = as.Date(c("2019-08-31", "2023-11-30", "2025-03-31", "2026-10-31")),
                     regimen = niveles_reg, relleno = c("a", "b", "a", "b"))
tema <- theme_minimal(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 11))
etiq_reg <- geom_text(data = bandas_reg, aes(x = ini + (fin - ini) / 2, y = Inf, label = regimen),
                      inherit.aes = FALSE, vjust = 1.5, size = 3, colour = gris)
sombra <- geom_rect(data = bandas_reg, aes(xmin = ini, xmax = fin, ymin = -Inf, ymax = Inf, fill = relleno),
                    inherit.aes = FALSE, alpha = 0.35, show.legend = FALSE)
relleno <- scale_fill_manual(values = c(a = "white", b = "grey88"))

# Figura 1: inflacion, depreciacion oficial y CCL (promedio movil de 3 meses) + brecha
f1d <- d %>% select(mes, `Inflación (IPC)` = pi_ng, `Depreciación oficial` = d_oficial,
                    `Depreciación CCL` = d_ccl) %>%
  pivot_longer(-mes) %>% group_by(name) %>%
  mutate(value = rollmean(value, 3, fill = NA, align = "right")) %>% ungroup() %>%
  mutate(name = factor(name, levels = c("Inflación (IPC)", "Depreciación oficial", "Depreciación CCL")))
f1 <- ggplot(f1d, aes(mes, value, colour = name)) + sombra + relleno + etiq_reg +
  geom_hline(yintercept = 0, colour = "grey60") + geom_line(aes(linewidth = name), na.rm = TRUE) +
  scale_linewidth_manual(values = c(1.1, 0.6, 0.6), guide = "none") +
  scale_colour_manual(values = c("grey15", azul, naranja)) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y", expand = c(0.01, 0)) +
  labs(x = NULL, y = "% mensual (promedio móvil de 3 meses)", colour = NULL) + tema
ggsave("output/figuras/f1_inflacion_depreciacion.pdf", f1, width = 7.5, height = 3.8)
ggsave("output/figuras/f1_inflacion_depreciacion.png", f1, width = 7.5, height = 3.8, dpi = 220)

f1b <- ggplot(d, aes(mes, brecha)) + sombra + relleno + etiq_reg +
  geom_line(colour = azul, linewidth = 0.7) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y", expand = c(0.01, 0)) +
  labs(x = NULL, y = "Brecha CCL / oficial (%)") + tema
ggsave("output/figuras/fa_brecha.pdf", f1b, width = 7.5, height = 3.2)
ggsave("output/figuras/fa_brecha.png", f1b, width = 7.5, height = 3.2, dpi = 220)

# Figura 2: pass-through de corto plazo por regimen, oficial vs CCL
f2d <- res %>% filter(y == "pi_ng") %>%
  mutate(x = factor(ifelse(x == "d_oficial", "Oficial", "CCL"), levels = c("Oficial", "CCL")),
         regimen = factor(regimen, levels = niveles_reg))
f2 <- ggplot(f2d, aes(regimen, sr, fill = x)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_col(position = position_dodge(0.75), width = 0.7) +
  geom_errorbar(aes(ymin = sr - 1.96 * se_sr, ymax = sr + 1.96 * se_sr),
                position = position_dodge(0.75), width = 0.2, colour = "grey30") +
  geom_text(aes(label = sprintf("%.2f", sr), y = sr + 1.96 * se_sr + 0.03),
            position = position_dodge(0.75), size = 3.2, colour = "grey20") +
  scale_fill_manual(values = c(Oficial = azul, CCL = naranja)) +
  labs(x = NULL, y = "Pass-through a 3 meses (elasticidad)", fill = NULL) + tema
ggsave("output/figuras/f2_pt_regimen.pdf", f2, width = 7, height = 3.8)
ggsave("output/figuras/f2_pt_regimen.png", f2, width = 7, height = 3.8, dpi = 220)

# Figura 3: pass-through movil (24 meses)
f3d <- movil %>% mutate(x = factor(x, levels = c("Oficial", "CCL")))
f3 <- ggplot(f3d, aes(mes, sr, colour = x, fill = x)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_vline(xintercept = cortes, linetype = "dashed", colour = "grey60") +
  geom_ribbon(aes(ymin = sr - 1.96 * se_sr, ymax = sr + 1.96 * se_sr), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = c(Oficial = azul, CCL = naranja)) +
  scale_fill_manual(values = c(Oficial = azul, CCL = naranja)) +
  annotate("text", x = cortes + 20, y = 0.95, hjust = 0, size = 3, colour = gris,
           label = c("Cepo", "Crawl y blend", "Bandas")) +
  scale_x_date(date_breaks = "1 year", date_labels = "%Y",
               limits = as.Date(c("2018-12-01", "2026-10-31"))) +
  coord_cartesian(ylim = c(-0.6, 1)) +
  labs(x = "Último mes de la ventana de 24 meses", y = "Pass-through a 3 meses",
       colour = NULL, fill = NULL) + tema
ggsave("output/figuras/f3_pt_movil.pdf", f3, width = 7.5, height = 3.8)
ggsave("output/figuras/f3_pt_movil.png", f3, width = 7.5, height = 3.8, dpi = 220)

# Figura del horizonte del traspaso (seccion 7c)
fh <- hor %>% filter(regimen == "Sin cepo", x == "d_oficial") %>%
  mutate(lab = etq6[y]) %>% select(lab, a, l) %>% rowwise() %>%
  mutate(df = list(full_join(a %>% filter(h <= 8) %>% select(h, ardl), l %>% select(h, lp), by = "h"))) %>%
  ungroup() %>% select(lab, df) %>% tidyr::unnest(df) %>%
  tidyr::pivot_longer(c(ardl, lp), names_to = "met", values_to = "v") %>%
  mutate(met = ifelse(met == "ardl", "ARDL (ecuación base)", "Proyecciones locales"),
         lab = factor(lab, levels = c("Bienes", "Nivel general", "Servicios")))
f4 <- ggplot(fh, aes(h, v, colour = lab, linetype = met)) +
  geom_hline(yintercept = 0, colour = "grey60") + geom_hline(yintercept = 1, colour = "grey80", linetype = "dotted") +
  geom_line(linewidth = 0.8) + geom_point(data = filter(fh, met == "Proyecciones locales"), size = 1.4) +
  scale_colour_manual(values = c(Bienes = naranja, `Nivel general` = azul, Servicios = "grey50")) +
  scale_x_continuous(breaks = 0:8) +
  labs(x = "Meses después de la depreciación", y = "Traspaso acumulado", colour = NULL, linetype = NULL) + tema
ggsave("output/figuras/fa_horizonte.pdf", f4, width = 7.5, height = 3.8)
ggsave("output/figuras/fa_horizonte.png", f4, width = 7.5, height = 3.8, dpi = 220)

# ---- 10. Resumen en consola --------------------------------------------------------------
cat("\nTabla 1\n"); print(as.data.frame(desc), digits = 3)
cat("\nTabla 2\n"); print(as.data.frame(res %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
cat("\nTabla 3\n"); print(as.data.frame(hr %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
cat("\nTabla 4 (brecha)\n"); print(as.data.frame(t4d), digits = 3); print(as.data.frame(ecm), digits = 3)
print(as.data.frame(ta3d), digits = 3)
cat("\nComponentes\n"); print(as.data.frame(comp %>% select(regimen, y, sr, se_sr) %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
cat("\nRobustez\n"); print(as.data.frame(robt %>% mutate(across(where(is.numeric), ~ round(.x, 3)))))
if (file.exists("output/tablas/validacion_bbg.csv")) print(read_csv("output/tablas/validacion_bbg.csv", show_col_types = FALSE))
cat("\nMovil: ultimos valores\n"); print(as.data.frame(movil %>% group_by(x) %>% slice_tail(n = 3) %>% select(mes, x, sr, se_sr)))

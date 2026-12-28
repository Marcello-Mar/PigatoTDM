# Verifica PIGATO TDM, modelli a 3 compartimenti (dalbavancina, modello Mariani): stima MAP
# indipendente con mrgsolve + mapbayr. mrgsolve integra le ODE, PIGATO usa la forma chiusa
# (autovalori della matrice di trasferimento). Per caso legge dal JSON: prior (CL, V1, Q, V2,
# Q3, V3), omega (SD log; 0 = fisso), sigma_prop, storia delle dosi, livelli, finestra AUC24,
# soglia e t_val per il tempo sotto soglia del forecast.
# Errore residuo: proporzionale su scala lineare, DV = CP*(1 + EPS(1)) (Monolix "proportional"),
# quando il caso ha errore = "lineare"; altrimenti additivo su scala log (log_transformation).
# OMEGA e SIGMA come varianze. AUC per integrazione (compartimento AUC).
#
# Uso: Rscript mapbayr_3cmt.R casi.json risultati.csv

suppressPackageStartupMessages({
  library(jsonlite)
  library(mrgsolve)
  library(mapbayr)
})
args <- commandArgs(trailingOnly = TRUE)
casi <- fromJSON(args[1], simplifyVector = FALSE)

code <- '
$PARAM @annotated @covariates
TVCL : 1  : CL (L/h)
TVV1 : 10 : V1 (L)
TVQ2 : 1  : Q2 (L/h)
TVV2 : 10 : V2 (L)
TVQ3 : 1  : Q3 (L/h)
TVV3 : 10 : V3 (L)
$PARAM @annotated
ETA1 : 0 : ETA su CL (convenzione mapbayr <= 0.10.x)
ETA2 : 0 : ETA su V1
ETA3 : 0 : ETA su Q2
ETA4 : 0 : ETA su V2
ETA5 : 0 : ETA su Q3
ETA6 : 0 : ETA su V3
$OMEGA 0.1 0.1 0.1 0.1 0.1 0.1
$SIGMA 0.01 0.01
$CMT @annotated
CENT : Centrale (mg) [ADM, OBS]
PER2 : Periferico 2 (mg) []
PER3 : Profondo 3 (mg) []
AUC  : AUC (mg*h/L) []
$MAIN
double CL = TVCL * exp(ETA(1) + ETA1);
double V1 = TVV1 * exp(ETA(2) + ETA2);
double Q2 = TVQ2 * exp(ETA(3) + ETA3);
double V2 = TVV2 * exp(ETA(4) + ETA4);
double Q3 = TVQ3 * exp(ETA(5) + ETA5);
double V3 = TVV3 * exp(ETA(6) + ETA6);
$ODE
dxdt_CENT = -(CL + Q2 + Q3) / V1 * CENT + Q2 / V2 * PER2 + Q3 / V3 * PER3;
dxdt_PER2 =  Q2 / V1 * CENT - Q2 / V2 * PER2;
dxdt_PER3 =  Q3 / V1 * CENT - Q3 / V3 * PER3;
dxdt_AUC  = CENT / V1;
$TABLE
double CP = CENT / V1;
ERRORE
$CAPTURE DV CP
$SET rtol = 1e-12, atol = 1e-14, maxsteps = 1e8
'
mod_log <- mcode("pk3_log", sub("ERRORE", "double DV = CP * exp(EPS(2));", code), quiet = TRUE)
mod_lin <- mcode("pk3_lin", sub("ERRORE", "double DV = CP * (1 + EPS(1));", code), quiet = TRUE)

ev_df <- function(dosi) do.call(rbind, lapply(dosi, function(s)
  data.frame(ID = 1, time = s$ore, evid = 1, cmt = 1, amt = s$dose, rate = s$dose / s$tinf,
             mdv = 1, DV = NA_real_)))
cov_df <- function(d, tv) { for (k in names(tv)) d[[paste0("TV", k)]] <- tv[[k]]; d }
PK <- c("CL", "V1", "Q2", "V2", "Q3", "V3")

ris <- list()
for (cs in casi) {
  pr <- cs$prior
  tv <- list(CL = pr$CL, V1 = pr$V1, Q2 = pr$Q, V2 = pr$V2, Q3 = pr$Q3, V3 = pr$V3)
  om <- sapply(PK, function(k) {
    v <- cs$omega[[if (k == "Q2") "Q" else k]]
    if (is.null(v)) 0 else v })
  if (identical(cs$errore, "lineare")) {
    mod <- mod_lin %>% smat(dmat(cs$sigma_prop^2, 0))
  } else {
    mod <- mod_log %>% smat(dmat(0, cs$sigma_prop^2))
  }
  mod <- mod %>% omat(dmat(om^2))

  d <- ev_df(cs$storia)
  o <- do.call(rbind, lapply(cs$livelli, function(l)
    data.frame(ID = 1, time = l$ore, evid = 0, cmt = 1, amt = 0, rate = 0, mdv = 0, DV = l$conc)))
  d <- rbind(d, o); d <- d[order(d$time, -d$evid), ]
  d <- cov_df(d, tv)

  # curva di popolazione sulla griglia di PIGATO
  pop <- mrgsim_df(zero_re(mod), data = d[d$evid == 1, ], tgrid = unlist(cs$tgrid), obsonly = TRUE)
  pop <- pop[match(round(unlist(cs$tgrid), 4), round(pop$time, 4)), ]
  pc <- unlist(cs$pop_curve)
  sc_pop <- max(abs(pop$CP - pc) / pmax(pc, 1e-3 * max(pc)))

  est <- mapbayest(mod, data = d, quantile_bound = 1e-300, verbose = FALSE, progress = FALSE)
  eta <- get_eta(est)
  p <- unlist(tv)
  for (i in which(om > 0)) p[i] <- p[i] * exp(eta[[paste0("ETA", i)]])

  m <- param(zero_re(mod), TVCL = p[["CL"]], TVV1 = p[["V1"]], TVQ2 = p[["Q2"]],
             TVV2 = p[["V2"]], TVQ3 = p[["Q3"]], TVV3 = p[["V3"]])
  fin <- cs$finestra
  t0 <- fin$start; t1 <- fin$start + fin$len
  out <- mrgsim_df(m, data = ev_df(fin$dosi)[, 1:6], tgrid = tgrid(t0, t1, fin$len / 4000), obsonly = TRUE)
  out <- out[out$time >= t0 - 1e-9 & out$time <= t1 + 1e-9, ]
  # primo tempo dopo t_val con C < soglia (griglia 0,05 h, poi uniroot), come il forecast
  t_x <- NA
  if (!is.null(cs$soglia)) {
    tv0 <- cs$t_val
    sim <- mrgsim_df(m, data = ev_df(cs$storia)[, 1:6], tgrid = tgrid(tv0, tv0 + 2400, 0.05), obsonly = TRUE)
    sim <- sim[sim$time >= tv0 - 1e-9, ]
    i <- which(sim$CP < cs$soglia)[1]
    if (!is.na(i)) {
      if (i == 1) t_x <- sim$time[1] else {
        f <- function(tt) mrgsim_df(m, data = ev_df(cs$storia)[, 1:6], tgrid = tt, obsonly = TRUE)$CP[1] - cs$soglia
        t_x <- uniroot(f, c(sim$time[i - 1], sim$time[i]), tol = 1e-8)$root
      }
    }
  }
  ris[[length(ris) + 1]] <- data.frame(
    id = cs$id, CL = p[["CL"]], V1 = p[["V1"]], Q = p[["Q2"]], V2 = p[["V2"]],
    Q3 = p[["Q3"]], V3 = p[["V3"]],
    AUC24 = (out$AUC[nrow(out)] - out$AUC[1]) * fin$fattore, Cmin = min(out$CP),
    t_sotto_soglia = t_x, scarto_max_pop = sc_pop)
}
res <- do.call(rbind, ris)
write.csv(res, args[2], row.names = FALSE)
cat(sprintf("mrgsolve %s, mapbayr %s, R %s\n", packageVersion("mrgsolve"),
            packageVersion("mapbayr"), getRversion()))
print(res, digits = 5)

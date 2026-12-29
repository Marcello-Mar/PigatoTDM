# Verifica PIGATO TDM: ricalcolo indipendente dei valori di popolazione (prior), di omega e sigma
# dalle formule delle pubblicazioni, a partire dalle covariate del paziente. Non usa codice PIGATO.
# Confronta con i valori che PIGATO ha passato al MAP (campi prior, omega_pubblicati/omega, sigma).
#
# Uso: Rscript prior_indipendenti.R casi.json confronto_prior.csv

suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
casi <- fromJSON(args[1], simplifyVector = FALSE)
w_cv <- function(cv) sqrt(log(1 + (cv / 100)^2))          # CV% log-normale -> SD log
nz <- function(x, d) if (is.null(x)) d else x

# ---- funzione renale (formule originali)
cockcroft_gault <- function(eta, peso, scr, sesso) {
  if (is.null(scr) || eta < 18) return(NA)
  v <- (140 - eta) * peso / (72 * scr); if (sesso == "Femmina") v * 0.85 else v }
ckd_epi_2021 <- function(eta, scr, sesso) {   # Inker LA, et al. N Engl J Med 2021;385:1737-1749
  if (is.null(scr) || eta < 18) return(NA)
  f <- sesso == "Femmina"; k <- if (f) 0.7 else 0.9; a <- if (f) -0.241 else -0.302
  142 * min(scr / k, 1)^a * max(scr / k, 1)^-1.2 * 0.9938^eta * (if (f) 1.012 else 1) }
mosteller <- function(peso, h) if (is.null(h)) NA else sqrt(peso * h / 3600)

# ---- taglia corporea e creatinina attesa
ffm_kg <- function(peso, h, eta, sesso) {      # Al-Sallami 2015 (< 18 anni), Janmahasatian 2005
  bmi <- peso / (h / 100)^2
  if (sesso == "Femmina") { j <- 9270 * peso / (8780 + 244 * bmi)
    if (eta < 18) j <- j * (1.11 + (1 - 1.11) / (1 + (max(eta, 0.01) / 7.1)^-1.1))
  } else { j <- 9270 * peso / (6680 + 216 * bmi)
    if (eta < 18) j <- j * (0.88 + (1 - 0.88) / (1 + (max(eta, 0.01) / 13.4)^-12.7)) }
  j }
scr_attesa <- function(eta, sesso) {            # Ceriotti 2008 fino a 15 anni, Johansson 2011 oltre (umol/L)
  a <- max(eta, 0.05)
  if (a <= 15) return(-2.37330 - 12.91367 * log(a) + 23.93581 * sqrt(a))
  if (a < 18) return(if (sesso == "Maschio") 9.5471 * a - 87.847 else 4.7137 * a - 15.347)
  if (sesso == "Maschio") 84 else 69.5 }

# ---- daptomicina
# CL da Wei 2020; V = Vss di Bradley 2014 (3-24 mesi) e Abdel-Rahman 2008 (2-17 anni)
WEI <- list(`3-6m` = c(19.7, 5.5, 0.1277), `7-12m` = c(19.6, 5.8, 0.1349), `13-24m` = c(21.8, 3.0, 0.1217),
            `2-6y` = c(20.0, 6.1, 0.13), `7-11y` = c(17.0, 5.7, 0.12), `12-17y` = c(11.0, 2.1, 0.11))
# Dvorchik 2004 (Tab. 3): CL = 0,807 + 0,0514*(CrCl - 91,2)/10 L/h; dialisi 0,269 L/h
cl_dvorchik <- function(crcl) max(0.807 + 0.0514 * (crcl - 91.2) / 10, 0)
f_renale <- function(egfr, rif_egfr, dialisi = FALSE) {
  rif <- cl_dvorchik(rif_egfr)
  if (dialisi) return(min(1, 0.269 / rif))
  min(1, cl_dvorchik(max(egfr, 0)) / rif) }
# Rhodin 2009, Tabella 2, serie empirica: GFR = 112 * (FFM/70)^0,632 * maturazione(PMA) mL/min, riportato
# a 1,73 m2. Senza altezza la correzione continua da eGFR non si applica (NA); in dialisi o con una fascia
# dichiarata a mano resta il GFR per 70 kg.
gfr_70kg <- function(gg, eg_sett) {
  pma <- nz(eg_sett, 40) + gg / 7
  112 * pma^3.33 / (55.4^3.33 + pma^3.33) }
egfr_atteso <- function(cv, dichiarata) {
  g <- gfr_70kg(cv$gg, cv$eg_sett)
  if (is.null(cv$altezza)) return(if (dichiarata) g else NA)
  g * (ffm_kg(cv$peso, cv$altezza, cv$gg / 365.25, cv$sesso) / 70)^0.632 * 1.73 / mosteller(cv$peso, cv$altezza) }
# Cohen-Wolkowiez 2012: lattanti sotto i 120 giorni
NEO <- c(CL = 21.0, V = 0.21, wCL = 0.203, wV = 0.302)
TETTO <- c("Lieve" = 90, "Moderata" = 60, "Grave" = 30, "ESRD" = 15)
# bedside sopra l'anno, Schwartz neonatale sotto (k = 0,31), come in renal.py
schwartz <- function(h, scr, eta) if (is.null(h) || is.null(scr)) NA else
  (if (eta < 1) 0.31 else 0.413) * h / scr
prior_dapto <- function(cv) {
  gg <- cv$gg; peso <- cv$peso; eta <- gg / 365.25; dia <- nz(cv$dialisi, "Nessuna")
  if (gg >= 4380 && gg < 6570 && grepl("HD|CCPD", dia)) {          # Lim 2021, scalato a 40 kg
    s <- peso / 40
    r <- list(CL = (0.0226 + 0.158) * s, V1 = 5.90 * s, wCL = 0.0878, wV = 0.112, sig = 0.085, tinf = 0.5)
  } else if (gg < 6570) {                        # Cohen-Wolkowiez 2012 / Wei 2020 + Dvorchik 2004
    if (gg < 120) {
      cl <- NEO[["CL"]] * peso / 1000
      v1 <- NEO[["V"]] * peso; wcl <- NEO[["wCL"]]; wv <- NEO[["wV"]]
    } else {
      b <- if (gg < 213) "3-6m" else if (gg < 365) "7-12m" else if (gg < 730) "13-24m" else
           if (gg < 2190) "2-6y" else if (gg < 4380) "7-11y" else "12-17y"
      p <- WEI[[b]]
      cl <- p[1] * peso / 1000; v1 <- p[3] * peso; wcl <- w_cv(100 * p[2] / p[1]); wv <- 0.25
    }
    cat <- sub(" .*", "", dia)
    att <- egfr_atteso(cv, grepl("HD|CCPD", dia) || cat %in% names(TETTO))
    if (grepl("HD|CCPD", dia)) {
      cl <- cl * f_renale(0, att, dialisi = TRUE)   # dialisi sotto i 12 anni: Lim non si applica
    } else {
      eg <- if (!is.null(cv$egfr)) cv$egfr else schwartz(cv$altezza, cv$crea, eta)
      if (cat %in% names(TETTO)) eg <- if (is.na(eg)) TETTO[[cat]] else min(eg, TETTO[[cat]])
      if (!is.na(eg) && !is.na(att) && eg < att) cl <- cl * f_renale(eg, att)
    }
    r <- list(CL = cl, V1 = v1, wCL = wcl, wV = wv, sig = 0.12,
              tinf = if (gg < 2190) 1 else 0.5)
  } else {                                                          # Soraluce 2018
    clcr <- cockcroft_gault(eta, peso, cv$crea, cv$sesso); if (is.na(clcr)) clcr <- 60
    # Tabella 3: "RE additive (log-scale)" 0,123 e' una varianza (ricavata dalla Figura 1),
    # quindi la SD su scala log e' sqrt(0,123) = 0,351
    r <- list(CL = 0.160 + 0.367 * clcr / 49, V1 = 12.30, wCL = w_cv(36.7), wV = w_cv(27.8),
              sig = sqrt(0.123), tinf = 0.5)
  }
  if (isTRUE(cv$crrt)) r$CL <- r$CL + cv$Sc * cv$Qef
  list(par = c(CL = r$CL, V1 = r$V1), om = c(CL = r$wCL, V1 = r$wV), sp = r$sig, sa = 0, tinf = r$tinf)
}

# ---- ciprofloxacina
prior_cipro <- function(cv, modello) {
  peso <- cv$peso; eta <- cv$gg / 365.25; eg <- cv$egfr
  if (grepl("^Hirt", modello)) {
    fw <- peso / 20; e <- nz(eg, 199)
    par <- c(CL = 9.07 * fw^0.75 * (e / 199)^0.337 * (max(eta, 0.01) / 7.3)^0.0828,
             V1 = 26.5 * fw, Q = 3.9 * fw^0.75, V2 = 17.4 * fw)
    om <- c(CL = 0.347, V1 = 0, Q = 0, V2 = 0); sp <- 0.423; sa <- 0
  } else if (grepl("^Rajagopalan", modello)) {
    fw <- peso / 70
    cl <- 30.3 * fw^0.75 * (1 + 0.045 * (eta - 2.5))
    if (!is.null(eg) && eg < 100) { f <- 0.145 / (0.145 + 0.167); cl <- cl * ((1 - f) + f * eg / 100) }
    par <- c(CL = cl, V1 = 56.7 * fw, Q = 37.5 * fw^0.75, V2 = 89.8 * fw)
    # Tabella II: il paper pubblica varianze, qui le SD su scala log
    om <- sqrt(c(CL = 0.0901, V1 = 0.120, Q = 0.165, V2 = 0.0963))
    sp <- sqrt(0.0711); sa <- sqrt(0.00169)   # errore combinato, via endovenosa
  } else {                                                          # Forrest 1993
    clcr <- nz(eg, ckd_epi_2021(eta, cv$crea, cv$sesso)); if (is.na(clcr)) clcr <- 90
    bsa <- mosteller(peso, cv$altezza); if (is.na(bsa)) bsa <- 1.73
    par <- c(CL = (0.00145 * clcr + 0.167) * peso, V1 = 0.69 * peso, Q = 38 * bsa / 1.73, V2 = 1.05 * peso)  # stampato 0,51: vedi models.py
    om <- c(CL = w_cv(44), V1 = w_cv(26), Q = w_cv(24), V2 = w_cv(33)); sp <- 0.15; sa <- 0
  }
  if (isTRUE(cv$crrt)) par[["CL"]] <- par[["CL"]] + cv$Sc * cv$Qef
  list(par = par, om = om, sp = sp, sa = sa, tinf = 1)
}

# ---- ceftriaxone (Hartman 2021, Tabella 2): riferimenti 14 kg ed eGFR 85,22 mL/min/1,73 m2.
# eGFR con l'equazione di Schwartz 2012 sulla sola creatinina, 42,3 * (altezza in m / creatinina)^0,79,
# quella citata dagli autori. Q e V2 non sono scalati sul peso. IIV ed errore residuo della tabella
# sono varianze: qui le SD su scala log.
prior_cef <- function(cv) {
  peso <- cv$peso
  eg <- NA
  if (!is.null(cv$altezza) && !is.null(cv$crea) && !is.na(cv$altezza) && !is.na(cv$crea))
    eg <- 42.3 * ((cv$altezza / 100) / cv$crea)^0.79
  if (is.na(eg)) eg <- nz(cv$egfr, 85.22)
  fw <- peso / 14
  par <- c(CL = 0.708 * fw^0.67 * (eg / 85.22)^0.575, V1 = 2.8 * fw^1.28, Q = 1.77, V2 = 2.9)
  if (isTRUE(cv$crrt)) par[["CL"]] <- par[["CL"]] + cv$Sc * cv$Qef
  list(par = par, om = sqrt(c(CL = 0.135, V1 = 0.427, Q = 0, V2 = 0)),
       sp = sqrt(0.0596), sa = 0, tinf = 0.5)
}

# ---- dalbavancina (allometria a 70 kg: clearance esponente 0,75, volumi lineari)
# Mariani: modello DALMATA_F6_S3_priorV3 (26/11/2026), a 3 compartimenti. "Mariani v1" è la versione a 2
# compartimenti dei casi B*, che l'app non propone: serve a provare il motore a 2 compartimenti.
prior_dalba <- function(cv, modello) {
  if (grepl("Mariani v1", modello)) {
    tv <- c(CL = 0.0305, V1 = 4.81, Q = 0.0081, V2 = 4.81); allo <- TRUE
    om <- c(CL = 0.198, V1 = 0, Q = 0, V2 = 0); sp <- 0.375
  } else if (grepl("Mariani", modello)) {
    tv <- c(CL = 0.0352, V1 = 2.68, Q = 1.02, V2 = 5.13, Q3 = 0.00786, V3 = 7.45); allo <- TRUE
    om <- c(CL = 0.277, V1 = 0.480, Q = 0, V2 = 0, Q3 = 0, V3 = 0); sp <- 0.327
  } else if (grepl("^Cojutti", modello)) { tv <- c(CL = 0.106, V1 = 17.4, Q = 0.103, V2 = 15.1); allo <- FALSE
    om <- c(CL = w_cv(36.21), V1 = w_cv(44.27), Q = 0, V2 = w_cv(62.34)); sp <- 0.18
  } else { tv <- c(CL = 0.0273, V1 = 3.6, Q = 0.0225, V2 = 6.4); allo <- TRUE
    om <- c(CL = w_cv(22), V1 = w_cv(17.3), Q = w_cv(55.9), V2 = w_cv(30.1)); sp <- 0.144 }
  if (allo) {
    f <- cv$peso / 70
    esp <- ifelse(names(tv) %in% c("CL", "Q", "Q3"), 0.75, 1)
    tv <- tv * f^esp
  }
  list(par = tv, om = om, sp = sp, sa = 0, tinf = 0.5)
}

# ---- aminoglicosidi
prior_amino <- function(cv, modello) {
  eta <- cv$gg / 365.25; peso <- cv$peso
  if (grepl("^Llanos", modello)) {
    ffm <- ffm_kg(peso, cv$altezza, eta, cv$sesso)
    pma <- nz(cv$eg_sett, 40) + cv$gg / 7
    gfr <- (ffm / 70)^0.75 * pma^3.33 / (55.4^3.33 + pma^3.33) * 112
    att <- scr_attesa(eta, cv$sesso); scr <- cv$crea * 88.4
    if (scr < 30) scr <- att                   # regola degli autori: sotto 30 umol/L si usa l'attesa
    cl <- 5.77 * gfr / 100 * (att / scr)^0.55
    par <- c(CL = cl, V1 = 21.6 * ffm / 70, Q = 0.62 * (ffm / 70)^0.75, V2 = 13.8 * ffm / 70)
    om <- c(CL = w_cv(sqrt(16^2 + 20.7^2)), V1 = w_cv(21.5), Q = 0, V2 = w_cv(62.4)); sp <- 0.275; sa <- 0.04
  } else if (grepl("^Alhadab", modello)) {
    f <- peso / 70
    par <- c(CL = 11.1 * f^0.75, V1 = 30.2 * f, Q = 4.26 * f^0.75, V2 = 14.9 * f)
    om <- c(CL = w_cv(33), V1 = w_cv(63.1), Q = 0, V2 = 0); sp <- 0.25; sa <- 0.5
  } else {
    f <- peso / 70
    par <- c(CL = 6.37 * f^0.75, V1 = 18.7 * f, Q = 0.39, V2 = 1.32)
    om <- c(CL = w_cv(sqrt(11.7^2 + 6.47^2)), V1 = w_cv(11.66), Q = 0, V2 = 0); sp <- 0.19; sa <- 0
  }
  if (isTRUE(cv$crrt)) par[["CL"]] <- par[["CL"]] + cv$Sc * cv$Qef
  list(par = par, om = om, sp = sp, sa = sa, tinf = 0.5)
}

rel <- function(a, b) ifelse(b == 0 & a == 0, 0, 100 * (a - b) / b)
ris <- list()
for (cs in casi) {
  dapto <- grepl("^(Wei|Lim|Soraluce|Cohen-Wolkowiez)", cs$modello)
  ind <- if (dapto) prior_dapto(cs$cov) else if (grepl("^Hartman", cs$modello)) prior_cef(cs$cov)
    else if (grepl("Mariani|^Cojutti|^Baiardi", cs$modello))
    prior_dalba(cs$cov, cs$modello) else if (grepl("^(Llanos|Alhadab|Hennig)", cs$modello))
    prior_amino(cs$cov, cs$modello) else prior_cipro(cs$cov, cs$modello)
  pig_om <- nz(cs$omega_pubblicati, cs$omega)
  k <- names(ind$par)
  dpar <- sapply(k, function(x) rel(cs$prior[[x]], ind$par[[x]]))
  dom <- sapply(k, function(x) rel(nz(pig_om[[x]], 0), ind$om[[x]]))
  ris[[length(ris) + 1]] <- data.frame(
    id = cs$id, modello = sub(",.*", "", cs$modello),
    max_scarto_prior_pct = max(abs(dpar)), max_scarto_omega_pct = max(abs(dom)),
    scarto_sigma_prop_pct = rel(cs$sigma_prop, ind$sp), scarto_sigma_add_pct = rel(cs$sigma_add, ind$sa),
    tinf_uguale = isTRUE(all.equal(cs$t_inf, ind$tinf)))
}
res <- do.call(rbind, ris)
write.csv(res, args[2], row.names = FALSE)
print(res, digits = 3)

# Verifica PIGATO TDM: ricalcolo indipendente delle formule renali, di taglia corporea e dell'AUC
# da due livelli, scritte dalle pubblicazioni. Non usa codice PIGATO, solo R di base.
#
# Uso: Rscript formule_indipendenti.R pigato_formule.csv confronto_formule.csv

args <- commandArgs(trailingOnly = TRUE)
d <- read.csv(args[1], stringsAsFactors = FALSE)
femmina <- function(x) x$sesso == "Femmina"

# Tabella 2 di Pierce 2021 come funzione lineare a tratti di log(K), nella parametrizzazione dei Metodi
k_u25 <- function(eta, k0, b1, b2, nodo) {
  e <- pmin(eta, 18)
  exp(log(k0) + log(b1) * pmin(e - nodo, 0) + log(b2) * pmax(e - nodo, 0)) }

formule <- list(
  schwartz = function(x) 41.3 * (x$altezza / 100) / x$scr,                       # Schwartz 2009, altezza in m
  ckid = function(x) ifelse(femmina(x), k_u25(x$eta, 36.1, 1.008, 1.023, 12),    # Pierce 2021, Tab. 2
                            k_u25(x$eta, 39.0, 1.008, 1.045, 12)) * (x$altezza / 100) / x$scr,
  ckid_cys = function(x) ifelse(femmina(x), k_u25(x$eta, 79.9, 1.004, 0.974, 12),
                                k_u25(x$eta, 87.2, 1.011, 0.960, 15)) / x$cys,
  neonatale = function(x) 0.31 * x$altezza / x$scr,                              # Smeets 2022, Tab. 4
  pretermine = function(x)                                                       # Wilhelm-Bals, abstract
    exp(log(2.32) + 0.64 * log(1000 * x$peso) - 0.62 * log(88.4 * x$scr)),
  cg = function(x) (140 - x$eta) * x$peso / (72 * x$scr) * (1 - 0.15 * femmina(x)),  # 15% in meno
  ckdepi = function(x) {                                                         # Inker 2021, Tab. 2
    k <- ifelse(femmina(x), 0.7, 0.9); a <- ifelse(femmina(x), -0.241, -0.302); r <- x$scr / k
    142 * ifelse(r <= 1, r^a, r^-1.200) * 0.9938^x$eta * ifelse(femmina(x), 1.012, 1) },
  ckdepi_cys = function(x) {                                                     # Inker 2012, Tab. 2
    r <- x$cys / 0.8
    133 * ifelse(r <= 1, r^-0.499, r^-1.328) * 0.996^x$eta * ifelse(femmina(x), 0.932, 1) },
  bsa = function(x) sqrt(x$altezza * x$peso) / 60,                               # Mosteller 1987
  ffm = function(x) {                                                            # Janmahasatian 2005 x Al-Sallami 2015
    bmi <- 1e4 * x$peso / x$altezza^2
    ad <- 9270 * x$peso / ifelse(femmina(x), 8780 + 244 * bmi, 6680 + 216 * bmi)
    m <- ifelse(femmina(x), 1.11 - 0.11 * x$eta^1.1 / (x$eta^1.1 + 7.1^1.1),
                0.88 + 0.12 * x$eta^12.7 / (x$eta^12.7 + 13.4^12.7))
    ad * ifelse(x$eta < 18, m, 1) },
  scr_attesa = function(x) {                                                     # forma clinPK
    a <- pmax(x$eta, 0.05); f15 <- function(a) -2.37330 - 12.91367 * log(a) + 23.93581 * sqrt(a)
    ad <- ifelse(femmina(x), 69.5, 84)
    ifelse(a <= 15, f15(a), ifelse(a >= 18, ad, f15(15) + (ad - f15(15)) * (a - 15) / 3)) },
  auc = function(x) {                                                            # Sawchuk-Zaske, AUC trapezio + log-trapezio
    ke <- log(x$c1 / x$c2) / (x$t2 - x$t1)
    cmax <- x$c1 * exp(ke * (x$t1 - x$tinf)); cmin <- cmax * exp(-ke * (x$tau - x$tinf))
    (x$tinf * (cmax + cmin) / 2 + (x$tau - x$tinf) * (cmax - cmin) / log(cmax / cmin)) * 24 / x$tau })

d$ricalcolo <- NA_real_
for (f in names(formule)) { i <- d$formula == f; d$ricalcolo[i] <- formule[[f]](d[i, ]) }
stopifnot(!anyNA(d$ricalcolo))
d$scarto_pct <- 100 * (d$valore - d$ricalcolo) / d$ricalcolo
tab <- aggregate(scarto_pct ~ formula, d, function(z) max(abs(z)))
tab$casi <- as.vector(table(d$formula)[tab$formula])
names(tab)[2] <- "max_scarto_pct"
write.csv(tab, args[2], row.names = FALSE)
cat("Scarto massimo PIGATO contro ricalcolo\n"); print(tab, digits = 3)

# ---- numeri stampati nelle pubblicazioni
pub <- function(che, calcolato, stampato) data.frame(che, calcolato, stampato, scarto = calcolato - stampato)
P <- rbind(
  pub("Pierce 2021: K creatinina M 1 anno", k_u25(1, 39.0, 1.008, 1.045, 12), 35.7),
  pub("Pierce 2021: K creatinina M 2 anni", k_u25(2, 39.0, 1.008, 1.045, 12), 36.0),
  pub("Pierce 2021: K creatinina M 18 anni", k_u25(18, 39.0, 1.008, 1.045, 12), 50.8),
  pub("Pierce 2021: K creatinina F 1 anno", k_u25(1, 36.1, 1.008, 1.023, 12), 33.1),
  pub("Pierce 2021: K creatinina F 2 anni", k_u25(2, 36.1, 1.008, 1.023, 12), 33.3),
  pub("Pierce 2021: K creatinina F 18 anni", k_u25(18, 36.1, 1.008, 1.023, 12), 41.4),
  pub("Pierce 2021: K cistatina M 1 anno", k_u25(1, 87.2, 1.011, 0.960, 15), 74.8),
  pub("Pierce 2021: K cistatina M 18 anni", k_u25(18, 87.2, 1.011, 0.960, 15), 77.1),
  pub("Pierce 2021: K cistatina F 1 anno", k_u25(1, 79.9, 1.004, 0.974, 12), 76.5),
  pub("Pierce 2021: K cistatina F 18 anni", k_u25(18, 79.9, 1.004, 0.974, 12), 68.3))
cat("\nNumeri pubblicati\n"); print(P, digits = 4)

cat("\nPretermine 1200 g, creatinina 0,8 mg/dL: con esponenti",
    round(2.32 * 1200^0.64 / (0.8 * 88.4)^0.62, 1), "- senza esponenti", round(2.32 * 1200 / (0.8 * 88.4), 1),
    "(inulina, pretermine: mediana 18,83, IQR 15,29-24,99)\n")

# AUC da due livelli contro AUC esatta di un'infusione a 1 compartimento allo stato stazionario (dose/CL)
g <- expand.grid(ke = c(0.05, 0.1, 0.2, 0.3, 0.5, 0.7), tau = c(6, 8, 12, 24), ti = c(0.5, 1, 2, 3))
cmax <- with(g, (1 - exp(-ke * ti)) / (ti * ke) / (1 - exp(-ke * tau)))          # dose 1, V 1
cmin <- with(g, cmax * exp(-ke * (tau - ti)))
g$err <- 100 * (with(g, ti * (cmax + cmin) / 2 + (cmax - cmin) / ke) * g$ke - 1)
cat("\nAUC, trapezio sull'infusione contro dose/CL: scarto da", round(min(g$err), 2), "a", round(max(g$err), 2),
    "%; con infusione <= 2 h da", round(min(g$err[g$ti <= 2]), 2), "%\n")

# ---- numeri pubblicati ricalcolabili (PDF letti il 28/12/2026)
scr_eq <- function(a) -2.37330 - 12.91367 * log(a) + 23.93581 * sqrt(a)
C <- data.frame(eta = c(7/12, 2, 4, 6, 8, 10, 12, 14),
                stampato = c(22.9, 22.5, 27.6, 33.1, 38.5, 43.6, 48.5, 53.1))
C$ricalcolo <- scr_eq(C$eta); C$scarto <- C$ricalcolo - C$stampato
cat("\nCeriotti 2008, Tab. 3, media all'eta centrale della fascia (umol/L)\n"); print(C, digits = 4)
cat("Punti centrali degli intervalli adulti di Ceriotti (Tab. 2): uomini", (64 + 104) / 2,
    "donne", (49 + 90) / 2, "- sono i valori usati dai 18 anni\n")

bmi_f <- function(w, h) 1e4 * w / h^2
jm <- function(w, h, m) 9270 * w / if (m) 6680 + 216 * bmi_f(w, h) else 8780 + 244 * bmi_f(w, h)
als <- function(w, h, a, m) jm(w, h, m) *
  if (m) 0.88 + 0.12 * a^12.7 / (a^12.7 + 13.4^12.7) else 1.11 - 0.11 * a^1.1 / (a^1.1 + 7.1^1.1)
cat("\nFFM, valori di controllo: uomo 70 kg 176 cm", round(jm(70, 176, TRUE), 2), "(56,13);",
    "donna 60 kg 163 cm", round(jm(60, 163, FALSE), 2), "(38,92);",
    "10 anni 32 kg 138 cm M", round(als(32, 138, 10, TRUE), 2), "(25,40) F",
    round(als(32, 138, 10, FALSE), 2), "(24,06)\n")

wb <- function(g, c) 2.32 * g^0.64 / c^0.62
cat("\nWilhelm-Bals sui valori mediani della sua tabella: pretermine 1420 g e 62 umol/L ->",
    round(wb(1420, 62), 1), "contro inulina 18,8; a termine 3600 g e 53 ->", round(wb(3600, 53), 1),
    "contro 35,6 (tre sole misure)\n")

mat <- function(pma, tm50, hill) pma^hill / (tm50^hill + pma^hill)
cat("\nRhodin 2009, GFR a 1 anno in frazione dell'adulto: serie teorica",
    round(100 * mat(40 + 365.25 / 7, 47.7, 3.40), 1), "%, serie empirica",
    round(100 * mat(40 + 365.25 / 7, 55.4, 3.33), 1), "% (articolo: 90%)\n")

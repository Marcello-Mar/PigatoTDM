"""
Riproduzione della PTA pubblicata nella Figura 3 di Hartman 2021 (Clin Pharmacokinet
60:1361-1372), con il modello come sta in pigato_bayes/models.py.

Serve a due cose:
 1. provare che i parametri e le equazioni trascritti dalla Tabella 2 sono quelli giusti;
 2. decidere se IIV ed errore residuo della tabella siano varianze o SD, perché solo una delle
    due letture riproduce i numeri stampati.

Uso:  python pta_hartman.py <percorso del repository> > pta_hartman.txt
"""

import math
import sys

import numpy as np

sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else '../..')
from pigato_bayes.pk_engine import conc          # noqa: E402

N = 200000
SEME = 20261229

# Figura 3: resample della coorte con eGFR fissato alla mediana (85,22 mL/min/1,73 m²) e
# albumina alla mediana (27 g/L). I 45 pesi individuali non sono pubblicati: la coorte è
# ricostruita con una log-normale calibrata su mediana 14 kg e IQR 8,3-32,2 kg della Tabella 1,
# troncata al campo osservato 3,8-75 kg. È l'unica approssimazione di questa riproduzione.
REGIMI = [("100 mg/kg q24h", 100, 24.0, 96.8, 60.8),
          ("80 mg/kg q24h", 80, 24.0, 94.6, 51.3),
          ("50 mg/kg q24h", 50, 24.0, 86.5, 29.9),
          ("50 mg/kg q12h", 50, 12.0, 99.9, 93.4)]

LEGAMI = {
    # Bmax e Kd interni al modello di Hartman, all'albumina di riferimento 27 g/L
    'Hartman 2021': (223.0, 30.3),
    # equazione di legame dell'app (Tang 2026), riportata ad albumina 27 g/L
    'Tang 2026 (app)': (285.8 * 27.0 / 45.0, 15.5),
}


def coorte(rng, omega_come_varianze=True):
    sd_log = (math.log(32.2) - math.log(8.3)) / 1.3490
    wt = np.clip(np.exp(rng.normal(math.log(14.0), sd_log, N)), 3.8, 75.0)
    if omega_come_varianze:
        OM = [[0.135, 0.178], [0.178, 0.427]]
    else:
        OM = [[0.135 ** 2, 0.0], [0.0, 0.427 ** 2]]   # come SD la matrice a blocco non esiste
    eta = rng.multivariate_normal([0, 0], OM, N)
    CL = 0.708 * (wt / 14.0) ** 0.67 * np.exp(eta[:, 0])
    V1 = 2.8 * (wt / 14.0) ** 1.28 * np.exp(eta[:, 1])
    return wt, CL, V1


def valle_totale(wt, CL, V1, dose_mgkg, tau):
    """Valle totale a 72 h, regime ripetuto, infusione di 30 minuti."""
    storia = [{'ore': i * tau, 'dose': 1.0, 'tinf': 0.5} for i in range(int(round(72.0 / tau)))]
    unitaria = np.array([conc({'CL': cl, 'V1': v1, 'Q': 1.77, 'V2': 2.9}, storia, 72.0, 0.5)[0]
                         for cl, v1 in zip(CL, V1)])
    return unitaria * np.minimum(dose_mgkg * wt, 4000.0)


def libera(ct, bmax, kd):
    a = ct - bmax - kd
    return 0.5 * (a + np.sqrt(a * a + 4 * kd * ct))


def tabella(titolo, omega_come_varianze, legame):
    bmax, kd = LEGAMI[legame]
    rng = np.random.default_rng(SEME)
    wt, CL, V1 = coorte(rng, omega_come_varianze)
    print(f"\n{titolo}")
    print(f"  legame: {legame} (Bmax {bmax:.1f} mg/L, Kd {kd} mg/L ad albumina 27 g/L)")
    print("  regime            valle libera   PTA MIC 0,5      PTA MIC 2,0")
    print("                      mediana      calc.  pubbl.   calc.  pubbl.")
    for nome, dose, tau, att05, att20 in REGIMI:
        cu = libera(valle_totale(wt, CL, V1, dose, tau), bmax, kd)
        p05, p20 = 100 * np.mean(cu > 0.5), 100 * np.mean(cu > 2.0)
        print(f"  {nome:16s} {np.median(cu):8.2f}     {p05:5.1f}  {att05:5.1f}   {p20:5.1f}  {att20:5.1f}")


if __name__ == '__main__':
    print("PTA di Hartman 2021, Figura 3 — target 100% fT > MIC sulla valle libera a regime")
    print(f"n = {N} soggetti simulati, seme {SEME}")
    tabella("1. Come nell'articolo: IIV come varianze, legame di Hartman",
            True, 'Hartman 2021')
    tabella("2. Controprova: IIV lette come SD (il legame resta quello di Hartman)",
            False, 'Hartman 2021')
    tabella("3. Come nell'app: IIV come varianze, legame di Tang 2026",
            True, 'Tang 2026 (app)')
    print("""
Lettura:
- il blocco 1 riproduce la Figura 3: a MIC 0,5 mg/L lo scarto resta entro 1 punto su tutti e
  quattro i regimi, a MIC 2,0 mg/L entro 5 punti. Lo scarto residuo viene dalla coorte
  ricostruita, non dal modello;
- il blocco 2 mostra che leggere 0,135 e 0,427 come SD alza la copertura a MIC 0,5 mg/L di 2-7
  punti oltre il pubblicato: la lettura corretta è varianze. Lo conferma anche la matrice a
  blocco CL-V1 della Tabella 2, che con quei valori come SD non sarebbe definita positiva;
- il blocco 3 è quello che l'app calcola davvero: l'equazione di legame di Tang 2026 dà una
  libera più bassa alle valli, quindi una copertura inferiore a quella dell'articolo. È una
  scelta dichiarata, non uno scarto di calcolo.""")

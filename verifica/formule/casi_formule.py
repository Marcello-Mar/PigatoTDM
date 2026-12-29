"""Griglia di casi per il controllo delle formule: scrive in un CSV i valori calcolati da PIGATO.

Uso: python casi_formule.py <repo> pigato_formule.csv
Il ricalcolo indipendente è in formule_indipendenti.R, che non usa codice PIGATO.
"""
import csv
import itertools
import sys

sys.path.insert(0, sys.argv[1])
from pigato_bayes import renal, rules  # noqa: E402

SESSI = ("Maschio", "Femmina")
COL = ["formula", "sesso", "eta", "peso", "altezza", "scr", "cys", "eg", "gg",
       "c1", "t1", "c2", "t2", "tau", "tinf", "valore"]
righe = []


def metti(formula, valore, **k):
    if valore is not None:
        righe.append({**dict.fromkeys(COL, ""), "formula": formula, "valore": repr(float(valore)), **k})


SCR = (0.15, 0.3, 0.5, 0.7, 0.9, 1.3, 2.5, 6.0)
CYS = (0.5, 0.8, 1.2, 3.0)
ETA = (0.02, 0.5, 0.99, 1, 2, 5, 11.99, 12, 13.5, 14.99, 15, 16.5, 17.99, 18, 21, 25, 26, 45, 80)
for s, e, c in itertools.product(SESSI, ETA, SCR):
    h, w = (50, 3.5) if e < 0.1 else (68, 8) if e < 1 else (min(75 + 6.2 * e, 172), min(8 + 3 * e, 72))
    b = dict(sesso=s, eta=e, scr=c, altezza=h, peso=w)
    metti("schwartz", renal.schwartz_bedside(h, c, e), **b)
    metti("ckid", renal.ckid_u25(h, c, e, s), **b)
    metti("neonatale", renal.schwartz_neonatale(h, c, e), **b)
    metti("cg", renal.cockcroft_gault(e, w, c, s), **b)
    metti("ckdepi", renal.ckd_epi_2021(e, c, s), **b)
for s, e, c in itertools.product(SESSI, ETA, CYS):
    metti("ckid_cys", renal.ckid_u25_cys(c, e, s), sesso=s, eta=e, cys=c)
    metti("ckdepi_cys", renal.ckd_epi_cys_2012(c, e, s), sesso=s, eta=e, cys=c)
for w, c, eg in itertools.product((0.6, 0.9, 1.2, 1.6, 2.3, 4.0), (0.3, 0.6, 0.8, 1.2), (24, 29, 32, 36.9)):
    metti("pretermine", renal.pretermine_peso_creatinina(w, c, eg), peso=w, scr=c, eg=eg)
for w, h in ((1.2, 38), (3.5, 50), (16, 102), (32, 140), (70, 175), (120, 165)):
    metti("bsa", renal.bsa_mosteller(w, h), peso=w, altezza=h)
    for s, e in itertools.product(SESSI, (0.05, 1, 3, 7.1, 13.4, 17.99, 18, 50)):
        metti("ffm", renal.ffm(w, h, e, s), peso=w, altezza=h, sesso=s, eta=e)
for s, e in itertools.product(SESSI, (0.01, 0.05, 0.2, 1, 4, 10, 15, 15.01, 16.5, 17.99, 18, 60)):
    metti("scr_attesa", renal.creatinina_attesa_umol(e, s), sesso=s, eta=e)
for ke, tau, ti in itertools.product((0.05, 0.12, 0.3, 0.6), (6, 8, 12, 24), (0.5, 1, 2)):
    for t1, t2 in ((ti, tau), (ti + 1, tau - 0.5)):
        c1 = 30.0
        c2 = c1 * 2.718281828459045 ** (-ke * (t2 - t1))
        metti("auc", rules.auc_da_due_livelli(c1, t1, c2, t2, tau, ti)[0],
              c1=c1, t1=t1, c2=repr(c2), t2=t2, tau=tau, tinf=ti)
with open(sys.argv[2], "w", newline="") as f:
    w = csv.DictWriter(f, COL, lineterminator="\n")
    w.writeheader()
    w.writerows(righe)
print(len(righe), "casi")

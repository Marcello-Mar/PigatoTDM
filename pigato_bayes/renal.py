"""
Funzione renale e descrittori di taglia corporea.

Le equazioni eGFR e la scelta della formula raccomandata per età sono
le stesse di PIGATO TDM (sezione eGFR), così che le due app diano lo
stesso numero sullo stesso paziente.

Riferimenti
  Schwartz GJ, et al. J Am Soc Nephrol 2009;20:629-637 (bedside, k=0.413)
  Pierce CB, et al. Kidney Int 2021;99:948-956 (CKiD U25)
  Smeets NJL, et al. J Am Soc Nephrol 2022;33:1277-1292 (Schwartz neonatale, k=0.31; nati a
    termine, 0-28 giorni: da 1 mese a 1 anno è un'estrapolazione)
  Wilhelm-Bals A, et al. Pediatr Nephrol 2020 (doi:10.1007/s00467-019-04257-z), pretermine:
    2,32 x peso(g)^0,64 / creatinina(µmol/L)^0,62; 44 neonati, mediana 3 giorni di vita, 36 fra
    28 e 32 settimane e 3 soli nati a termine (oltre i primi giorni, e nel nato a termine, è
    un'estrapolazione; R² 0,52, che scende a 0,38 corretto per l'ottimismo)
  Cockcroft DW, Gault MH. Nephron 1976;16:31-41
  Inker LA, et al. N Engl J Med 2021;385:1737-1749 (CKD-EPI 2021)
  Pierce CB, et al. Kidney Int 2021;99:948-956, tab. 2 (CKiD U25 cistatina C)
  Inker LA, et al. N Engl J Med 2012;367:20-29, tab. 2 (CKD-EPI cistatina C 2012)
  Mosteller RD. N Engl J Med 1987;317:1098 (BSA)
  Al-Sallami HS, et al. Clin Pharmacokinet 2015;54:1169-1178 (FFM pediatrica)
  Janmahasatian S, et al. Clin Pharmacokinet 2005;44:1051-1065 (FFM adulto)
  Ceriotti F, et al. Clin Chem 2008;54:559-566 (creatinina attesa fino a 15 anni)
  Johansson ÅM, et al. Ther Drug Monit 2011;33:711-718 (creatinina attesa: raccordi 15-17 anni e
    valori adulti)
"""

import math

MGDL_TO_UMOL = 88.4


def bsa_mosteller(peso_kg, altezza_cm):
    if not peso_kg or not altezza_cm:
        return None
    return math.sqrt(peso_kg * altezza_cm / 3600.0)


def schwartz_bedside(altezza_cm, scr_mgdl, eta_anni):
    if not (altezza_cm and scr_mgdl and eta_anni is not None) or not (1 <= eta_anni <= 18):
        return None
    return 0.413 * altezza_cm / scr_mgdl


# Schwartz GJ, et al. Pediatrics 1976;58:259-263 (formula originale, creatinina con metodo di
# Jaffé): eGFR = k × altezza(cm)/creatinina(mg/dL), k = 0,55. Serve al modello di ciprofloxacina
# di Hirt 2021, che cita esplicitamente questa formula e non quella rivista del 2009. Le k per
# fascia d'età di uso comune (0,45 nel lattante, 0,7 nel maschio adolescente) vengono da lavori
# successivi e Hirt non dice quale abbia usato: qui si tiene 0,55 per tutte le età.
SCHWARTZ_1976_K = 0.55


def schwartz_1976(altezza_cm, scr_mgdl, k=SCHWARTZ_1976_K):
    if not (altezza_cm and scr_mgdl):
        return None
    return k * altezza_cm / scr_mgdl


# Schwartz GJ, et al. Kidney Int 2012;82:445-453, equazione sulla sola creatinina:
# eGFR = 42,3 × (altezza(m)/creatinina(mg/dL))^0,79. L'esponente sta sul rapporto, non
# sull'altezza. Serve al modello di ceftriaxone di Hartman 2021, che è costruito su questa
# scala e non sulla formula bedside del 2009 (0,413 × altezza/creatinina) usata altrove
# nell'app: alla creatinina del bambino piccolo le due divergono, perché l'esponente 0,79
# comprime il campo di variazione.
def schwartz_ckid_2012(altezza_cm, scr_mgdl):
    if not (altezza_cm and scr_mgdl):
        return None
    return 42.3 * ((altezza_cm / 100.0) / scr_mgdl) ** 0.79


def ckid_u25(altezza_cm, scr_mgdl, eta_anni, sesso):
    if not (altezza_cm and scr_mgdl and eta_anni is not None) or not (1 <= eta_anni <= 25):
        return None
    maschio = (sesso == "Maschio")
    if eta_anni < 12:
        k = (39.0 if maschio else 36.1) * (1.008 ** (eta_anni - 12))
    elif eta_anni < 18:
        k = 39.0 * (1.045 ** (eta_anni - 12)) if maschio else 36.1 * (1.023 ** (eta_anni - 12))
    else:
        k = 50.8 if maschio else 41.4
    return k * (altezza_cm / 100.0) / scr_mgdl


def schwartz_neonatale(altezza_cm, scr_mgdl, eta_anni):
    if not (altezza_cm and scr_mgdl and eta_anni is not None) or eta_anni >= 1:
        return None
    return 0.31 * altezza_cm / scr_mgdl


def pretermine_peso_creatinina(peso_kg, scr_mgdl, eg_sett):
    """Wilhelm-Bals: peso in grammi, creatinina in µmol/L, entrambi con esponente.

    Nei nati a termine l'equazione poggia su tre sole misure di clearance dell'inulina.
    """
    if not (peso_kg and scr_mgdl and eg_sett) or eg_sett >= 37:
        return None
    return 2.32 * (peso_kg * 1000.0) ** 0.64 / (scr_mgdl * MGDL_TO_UMOL) ** 0.62


def cockcroft_gault(eta_anni, peso_kg, scr_mgdl, sesso):
    """mL/min, non indicizzata. Solo adulto."""
    if not (peso_kg and scr_mgdl and eta_anni is not None) or eta_anni < 18:
        return None
    v = ((140 - eta_anni) * peso_kg) / (72 * scr_mgdl)
    return v * 0.85 if sesso == "Femmina" else v


def ckd_epi_2021(eta_anni, scr_mgdl, sesso):
    if not (scr_mgdl and eta_anni is not None) or eta_anni < 18:
        return None
    f = (sesso == "Femmina")
    kap = 0.7 if f else 0.9
    al = -0.241 if f else -0.302
    return (142 * min(scr_mgdl / kap, 1) ** al * max(scr_mgdl / kap, 1) ** -1.2
            * 0.9938 ** eta_anni * (1.012 if f else 1.0))


def ckid_u25_cys(cys_mgl, eta_anni, sesso):
    """CKiD U25 a cistatina C (IFCC), 1–25 anni: eGFR = K / cisC."""
    if not (cys_mgl and eta_anni is not None) or not (1 <= eta_anni <= 25):
        return None
    if sesso == "Maschio":
        if eta_anni < 15:
            k = 87.2 * 1.011 ** (eta_anni - 15)
        elif eta_anni < 18:
            k = 87.2 * 0.960 ** (eta_anni - 15)
        else:
            k = 77.1
    else:
        if eta_anni < 12:
            k = 79.9 * 1.004 ** (eta_anni - 12)
        elif eta_anni < 18:
            k = 79.9 * 0.974 ** (eta_anni - 12)
        else:
            k = 68.3
    return k / cys_mgl


def ckd_epi_cys_2012(cys_mgl, eta_anni, sesso):
    """CKD-EPI 2012 a cistatina C, adulto."""
    if not (cys_mgl and eta_anni is not None) or eta_anni < 18:
        return None
    x = cys_mgl / 0.8
    return (133 * min(x, 1) ** -0.499 * max(x, 1) ** -1.328 * 0.996 ** eta_anni
            * (0.932 if sesso == "Femmina" else 1.0))


def formula_raccomandata(eta_anni, eg_sett=None, eta_giorni=None):
    """Stessa logica di PIGATO TDM. Restituisce (chiave, etichetta)."""
    if eg_sett and eg_sett < 37 and eta_anni is not None and eta_anni < 1:
        return "pretermine", "Pretermine (<37 sett.): stima peso/creatinina; formule standard non validate"
    if eta_anni is None:
        return None, "Età mancante"
    if eta_anni < 1 / 12:
        return "neonatale", "Neonato (<1 mese): Schwartz neonatale k=0,31, con cautela; seguire l'andamento"
    if eta_anni < 1:
        return "neonatale", "Lattante (<1 anno): Schwartz neonatale k=0,31; interpretare con cautela"
    if eta_anni < 25:
        return "ckid", "1–25 anni: CKiD U25 (KDIGO 2024); in alternativa Schwartz bedside"
    return "ckdepi", "Adulto: CKD-EPI 2021 senza coefficiente etnico"


ETICHETTE = {
    "schwartz": "Schwartz bedside 2009",
    "ckid": "CKiD U25",
    "neonatale": "Schwartz neonatale (k=0,31)",
    "pretermine": "Pretermine peso/creatinina",
    "cg": "Cockcroft-Gault",
    "ckdepi": "CKD-EPI 2021",
    "ckid_cys": "CKiD U25 cistatina C",
    "ckdepi_cys": "CKD-EPI 2012 cistatina C",
}
CISTATINA = ("ckid_cys", "ckdepi_cys")


def egfr_tutte(eta_anni, sesso, peso_kg, altezza_cm, scr_mgdl, eg_sett=None, cys_mgl=None):
    """Tutte le stime applicabili. Valori indicizzati in mL/min/1,73 m², tranne CG (mL/min)."""
    r = {
        "schwartz": schwartz_bedside(altezza_cm, scr_mgdl, eta_anni),
        "ckid": ckid_u25(altezza_cm, scr_mgdl, eta_anni, sesso),
        "neonatale": schwartz_neonatale(altezza_cm, scr_mgdl, eta_anni),
        "pretermine": pretermine_peso_creatinina(peso_kg, scr_mgdl, eg_sett),
        "cg": cockcroft_gault(eta_anni, peso_kg, scr_mgdl, sesso),
        "ckdepi": ckd_epi_2021(eta_anni, scr_mgdl, sesso),
        "ckid_cys": ckid_u25_cys(cys_mgl, eta_anni, sesso),
        "ckdepi_cys": ckd_epi_cys_2012(cys_mgl, eta_anni, sesso) if (eta_anni or 0) >= 25 else None,
    }
    return {k: v for k, v in r.items() if v is not None}


def _egfr_creatinina(chiave, eta_anni, sesso, peso_kg, altezza_cm, scr, eg_sett):
    return {"schwartz": lambda: schwartz_bedside(altezza_cm, scr, eta_anni),
            "ckid": lambda: ckid_u25(altezza_cm, scr, eta_anni, sesso),
            "neonatale": lambda: schwartz_neonatale(altezza_cm, scr, eta_anni),
            "pretermine": lambda: pretermine_peso_creatinina(peso_kg, scr, eg_sett),
            "ckdepi": lambda: ckd_epi_2021(eta_anni, scr, sesso)}[chiave]()


def creatinina_equivalente(chiave, eta_anni, sesso, peso_kg, altezza_cm, eg_sett, egfr_obiettivo):
    """
    Creatinina che, con la formula a creatinina `chiave`, darebbe `egfr_obiettivo`.
    Serve a passare ai modelli PK (che usano la creatinina) la funzione renale
    stimata con la cistatina quando la creatinina non è attendibile.
    """
    lo, hi = 0.02, 30.0
    if _egfr_creatinina(chiave, eta_anni, sesso, peso_kg, altezza_cm, lo, eg_sett) is None:
        return None
    for _ in range(80):                      # eGFR decresce con la creatinina
        mid = math.sqrt(lo * hi)
        if _egfr_creatinina(chiave, eta_anni, sesso, peso_kg, altezza_cm, mid, eg_sett) > egfr_obiettivo:
            lo = mid
        else:
            hi = mid
    return math.sqrt(lo * hi)


def egfr_scelta(eta_anni, sesso, peso_kg, altezza_cm, scr_mgdl, eg_sett=None, cys_mgl=None,
                muscolo_ridotto=False, glucocorticoidi=False):
    """
    Restituisce dict con la formula raccomandata, il valore indicizzato,
    la clearance assoluta (eGFR × BSA/1,73), gli avvisi e la creatinina da
    passare ai modelli PK ('crea_modelli'), oppure None se non calcolabile.

    Con massa muscolare ridotta la creatinina sovrastima il filtrato: se c'è la
    cistatina C la formula raccomandata diventa quella a cistatina (CKiD U25 fino
    a 25 anni, CKD-EPI 2012 oltre) e ai modelli si passa la creatinina equivalente.
    """
    tutte = egfr_tutte(eta_anni, sesso, peso_kg, altezza_cm, scr_mgdl, eg_sett, cys_mgl)
    chiave, nota = formula_raccomandata(eta_anni, eg_sett)
    avvisi = []
    chiave_cr = chiave
    if chiave not in tutte:
        # ripiego: prima stima disponibile nell'ordine di preferenza
        for k in ("ckid", "schwartz", "ckdepi", "neonatale", "pretermine"):
            if k in tutte:
                nota = f"{nota}. Non calcolabile con i dati inseriti: usata {ETICHETTE[k]}"
                chiave = chiave_cr = k
                break
        else:
            chiave = chiave_cr = None
    crea_modelli = scr_mgdl
    if muscolo_ridotto:
        k_cys = "ckid_cys" if (eta_anni or 0) < 25 else "ckdepi_cys"
        if eta_anni is not None and eta_anni < 1:
            avvisi.append("Massa muscolare ridotta sotto 1 anno: nessuna formula a cistatina C validata (CKiD "
                          "U25 da 1 anno); stima da creatinina da considerare limite superiore.")
        elif k_cys in tutte:
            nota = ("Massa muscolare ridotta: la creatinina sovrastima il filtrato, applicata la cistatina C "
                    + ("(CKiD U25)" if k_cys == "ckid_cys" else "(CKD-EPI 2012)")
                    + " senza formule combinate.")
            chiave = k_cys
            if chiave_cr:
                eq = creatinina_equivalente(chiave_cr, eta_anni, sesso, peso_kg, altezza_cm, eg_sett, tutte[k_cys])
                if eq:
                    crea_modelli = eq
                    avvisi.append(f"Creatinina applicata ai modelli PK: equivalente alla stima da cistatina  "
                                  f"({eq:.2f} mg/dL invece di {scr_mgdl:.2f})".replace(".", ","))
        else:
            avvisi.append("Massa muscolare ridotta: la stima da creatinina sovrastima il filtrato (anche di "
                          "più volte). Indicato il dosaggio della cistatina C; con farmaci a basso indice "
                          "terapeutico i livelli prevalgono sull'eGFR.")
    if chiave in ("neonatale", "pretermine") and eta_anni * 365.25 > 28:
        avvisi.append("Oltre i 28 giorni di vita questa formula è un'estrapolazione: è stata sviluppata "
                      + ("in pretermine nei primi giorni di vita." if chiave == "pretermine"
                         else "in nati a termine di 0–28 giorni."))
    if glucocorticoidi and chiave in CISTATINA:
        avvisi.append("Glucocorticoidi sistemici: aumentano la cistatina C indipendentemente dal filtrato, "
                      "quindi questa stima può sottostimare la funzione renale.")
    if chiave is None:
        return {"tutte": tutte, "chiave": None, "valore": None, "assoluta": None, "nota": nota,
                "avvisi": avvisi, "crea_modelli": crea_modelli}
    bsa = bsa_mosteller(peso_kg, altezza_cm)
    val = tutte[chiave]
    ass = val * bsa / 1.73 if bsa else None
    return {"tutte": tutte, "chiave": chiave, "etichetta": ETICHETTE[chiave],
            "valore": val, "assoluta": ass, "bsa": bsa, "nota": nota, "avvisi": avvisi,
            "crea_modelli": crea_modelli, "creatinina": scr_mgdl, "cistatina": cys_mgl, "muscolo_ridotto": bool(muscolo_ridotto),
            "glucocorticoidi": bool(glucocorticoidi)}


# ------------------------------------------------------------------
# Descrittori per i modelli degli aminoglicosidi
# ------------------------------------------------------------------

def bmi(peso_kg, altezza_cm):
    if not peso_kg or not altezza_cm:
        return None
    return peso_kg / (altezza_cm / 100.0) ** 2


def ffm(peso_kg, altezza_cm, eta_anni, sesso):
    """Fat-free mass (kg): Al-Sallami 2015 sotto i 18 anni, Janmahasatian 2005 nell'adulto.

    Equazioni stampate: Al-Sallami 6a e 6b, Janmahasatian 20 e 21. Al-Sallami è costruita su dati da 3 a 29 anni: sotto i 3 anni la massa magra è
    un'estrapolazione, e nel neonato il fattore di maturazione tende al suo asintoto (0,88 nel
    maschio, 1,11 nella femmina), cioè al modello dell'adulto riscalato e non a un dato misurato.
    Conta dove la FFM entra in un prior pediatrico: gentamicina (Llanos-Paez, che la usa anche nel
    pretermine) e riferimento renale per età (egfr_atteso_eta).
    """
    b = bmi(peso_kg, altezza_cm)
    if b is None:
        return None
    if sesso == "Femmina":
        base = 9270.0 * peso_kg / (8780.0 + 244.0 * b)
        if eta_anni is not None and eta_anni < 18:
            return (1.11 + (1 - 1.11) / (1 + (max(eta_anni, 0.01) / 7.1) ** -1.1)) * base
        return base
    base = 9270.0 * peso_kg / (6680.0 + 216.0 * b)
    if eta_anni is not None and eta_anni < 18:
        return (0.88 + (1 - 0.88) / (1 + (max(eta_anni, 0.01) / 13.4) ** -12.7)) * base
    return base


def creatinina_attesa_umol(eta_anni, sesso):
    """Creatinina sierica media attesa per età (µmol/L).

    Composizione presa da Johansson ÅM, et al. Ther Drug Monit 2011;33:711-718:
    fino a 15 anni l'equazione di Ceriotti 2008, fra 15 e 17 due raccordi lineari degli autori,
    dai 18 anni 84 µmol/L negli uomini e 69,5 nelle donne, che Johansson cita da Junge 2004.
    Quei due valori non sono le medie stampate da Junge (81 e 69 µmol/L con metodo enzimatico):
    sono i punti centrali degli intervalli adulti della Tabella 2 di Ceriotti (64–104 negli uomini,
    49–90 nelle donne), quindi la provenienza più probabile è Ceriotti e non Junge, che Johansson
    cita. Si usano perché il modello di Johansson è costruito su di essi. Fra 17 e 18 anni
    l'articolo non dà un'equazione: qui le due rette vengono prolungate fino a 18, dove valgono
    esattamente 84 e 69,5 (assunzione).
    """
    a = max(eta_anni, 0.05)
    if a <= 15:
        return -2.37330 - 12.91367 * math.log(a) + 23.93581 * math.sqrt(a)
    if a < 18:
        return 9.5471 * a - 87.847 if sesso == "Maschio" else 4.7137 * a - 15.347
    return 84.0 if sesso == "Maschio" else 69.5


def pma_settimane(eta_giorni, eg_sett=None):
    """Età postmestruale in settimane (EG alla nascita, default 40)."""
    return (eg_sett or 40.0) + eta_giorni / 7.0


# Rhodin MM, et al. Pediatr Nephrol 2009;24:67-76, Tabella 2:
# l'articolo pubblica tre serie di parametri, una per descrittore di taglia, e non vanno mescolate.
#   teorica, massa grassa normale (NFM), esponente 0,75: GFR maturo 121 mL/min (IC 117-125),
#     TM50 47,7 settimane (45,1-50,5), Hill 3,40 (3,03-3,80), preferita dagli autori
#     ("we prefer to rely on the theory... supporting an exponent of 0.75");
#   empirica, massa magra (FFM), esponente stimato 0,632 (IC 0,59-0,68): GFR maturo 112 mL/min
#     (107-117), TM50 55,4 settimane (51,2-60,2), Hill 3,33 (2,97-3,71);
#   superficie corporea: 101 mL/min, TM50 52,7 settimane, Hill 3,30.
# Qui si usa la serie empirica con la massa magra, perché è completamente specificata: la serie
# teorica richiede la massa grassa normale, di cui l'articolo non pubblica la frazione di grasso,
# e applicarla al peso totale mescolerebbe due scale. È anche la serie che Llanos-Paez 2017 usa
# nel modello della gentamicina (models._llanos_paez), con la FFM di Al-Sallami.
# Nota sull'esponente: _llanos_paez applica a questa stessa serie l'esponente 0,75 sulla massa
# magra, non lo 0,632 con cui Rhodin l'ha stimata. È una scelta degli autori di Llanos-Paez e
# l'app la riproduce fedelmente, perché la loro clearance di 5,77 L/h è stimata con quella
# formula; qui, dove il GFR atteso serve per sé, si usa l'esponente della serie.
GFR_MATURO = 112.0      # mL/min per 70 kg di massa magra
GFR_PMA50 = 55.4        # settimane di età postmestruale
GFR_HILL = 3.33
GFR_ESPONENTE = 0.632


def maturazione_gfr(eta_giorni, eg_sett=None):
    """Frazione di maturazione del GFR (0–1) all'età postmestruale del paziente."""
    pma = pma_settimane(eta_giorni, eg_sett)
    return pma ** GFR_HILL / (GFR_PMA50 ** GFR_HILL + pma ** GFR_HILL)


def egfr_atteso_eta(eta_giorni, eg_sett=None, peso=None, altezza=None, sesso=None):
    """eGFR fisiologico atteso per l'età, in mL/min/1,73 m², oppure None.

    GFR = 112 × (FFM/70)^0,632 × maturazione(PMA), in mL/min, riportato poi alla scala
    indicizzata (× 1,73/BSA di Mosteller) prima di confrontarlo con un eGFR stimato dalla
    creatinina. Senza peso, altezza e sesso la massa magra e la superficie non si calcolano
    e la funzione restituisce None: confrontare le due scale darebbe un riferimento troppo
    alto nel bambino piccolo e quindi una riduzione spuria della clearance. Sotto i 3 anni la
    massa magra di Al-Sallami è essa stessa un'estrapolazione (vedi ffm), ed è l'età in cui
    questo riferimento pesa di più: va dichiarato nel referto.
    """
    if not sesso:
        return None
    bsa = bsa_mosteller(peso, altezza)
    eta = (eta_giorni / 365.25) if eta_giorni is not None else None
    massa_magra = ffm(peso, altezza, eta, sesso)
    if not bsa or not massa_magra:
        return None
    gfr = GFR_MATURO * maturazione_gfr(eta_giorni, eg_sett)
    return gfr * (massa_magra / 70.0) ** GFR_ESPONENTE * 1.73 / bsa


def gfr_maturo_70kg(eta_giorni, eg_sett=None):
    """GFR atteso per l'età in mL/min per 70 kg di massa magra (scala di Rhodin)."""
    return GFR_MATURO * maturazione_gfr(eta_giorni, eg_sett)

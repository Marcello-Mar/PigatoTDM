"""
Motori PK (1, 2 e 3 compartimenti, infusione a velocità costante, sovrapposizione
lineare delle dosi) e stimatore bayesiano MAP generico.

Una dose è un dict {'ore': t di inizio infusione (h da t0), 'dose': mg,
'tinf': durata infusione in h (facoltativa)}. Un livello è {'ore', 'conc'}.
"""

import numpy as np
from scipy.optimize import minimize

PARAMETRI = ('CL', 'V1', 'Q', 'V2', 'Q3', 'V3')


def _tinf(s, t_inf_default):
    v = s.get('tinf')
    return float(v) if v and v > 0 else float(t_inf_default)


def conc_1cmt(CL, V, storia, t, t_inf=0.5):
    """Concentrazione (mg/L) a uno o più tempi t."""
    t = np.atleast_1d(np.asarray(t, dtype=float))
    C = np.zeros_like(t)
    if CL <= 0 or V <= 0:
        return C
    ke = CL / V
    for s in storia:
        ti = _tinf(s, t_inf)
        dt = t - s['ore']
        k0 = s['dose'] / ti
        dur = np.clip(dt, 0, ti)
        fase = (k0 / CL) * -np.expm1(-ke * dur)   # 1 − e^(−x) senza cancellazione per x piccolo
        post = np.where(dt > ti, np.exp(-ke * (dt - ti)), 1.0)
        C += np.where(dt > 0, fase * post, 0.0)
    return np.maximum(C, 0.0)


def conc_2cmt(CL, V1, Q, V2, storia, t, t_inf=0.5):
    t = np.atleast_1d(np.asarray(t, dtype=float))
    C = np.zeros_like(t)
    if min(CL, V1, Q, V2) <= 0:
        return conc_1cmt(CL, V1 + max(V2, 0), storia, t, t_inf)
    k10, k12, k21 = CL / V1, Q / V1, Q / V2
    s_ = k10 + k12 + k21
    d_ = max(s_ ** 2 - 4 * k10 * k21, 0.0)
    a = (s_ + np.sqrt(d_)) / 2
    # β = k10·k21/α (prodotto delle radici): evita la cancellazione numerica di (s − √d)/2
    # quando k10·k21 << s², che con parametri estremi darebbe β = 0 e divisione per zero
    b = k10 * k21 / a
    if abs(a - b) < 1e-12:
        return conc_1cmt(CL, V1 + V2, storia, t, t_inf)
    A = (k21 - a) / ((b - a) * V1)
    B = (k21 - b) / ((a - b) * V1)
    for s in storia:
        ti = _tinf(s, t_inf)
        dt = t - s['ore']
        k0 = s['dose'] / ti
        dur = np.clip(dt, 0, ti)
        rest = np.clip(dt - ti, 0, None)
        c = k0 * ((A / a) * -np.expm1(-a * dur) * np.exp(-a * rest)
                  + (B / b) * -np.expm1(-b * dur) * np.exp(-b * rest))
        C += np.where(dt > 0, c, 0.0)
    return np.maximum(C, 0.0)


def _autovalori_3cmt(CL, V1, Q2, V2, Q3, V3):
    """Autovalori (negativi) e coefficienti di C(t) per un bolo unitario nel compartimento centrale."""
    K = np.array([[-(CL + Q2 + Q3) / V1, Q2 / V2, Q3 / V3],
                  [Q2 / V1, -Q2 / V2, 0.0],
                  [Q3 / V1, 0.0, -Q3 / V3]])
    w, U = np.linalg.eig(K)
    coef = U[0] * np.linalg.inv(U)[:, 0] / V1      # C(t) = Σ coef_i · e^(w_i·t) per 1 mg
    return w.real, coef.real


def conc_3cmt(CL, V1, Q2, V2, Q3, V3, storia, t, t_inf=0.5):
    """Tre compartimenti, infusione a velocità costante, sovrapposizione lineare."""
    t = np.atleast_1d(np.asarray(t, dtype=float))
    C = np.zeros_like(t)
    if min(CL, V1, Q2, V2) <= 0:
        return C
    if Q3 <= 0 or V3 <= 0:
        return conc_2cmt(CL, V1, Q2, V2, storia, t, t_inf)
    w, coef = _autovalori_3cmt(CL, V1, Q2, V2, Q3, V3)
    if np.any(w >= 0):                              # parametri degeneri: nessuna fase di eliminazione
        return conc_2cmt(CL, V1, Q2, V2, storia, t, t_inf)
    for s in storia:
        ti = _tinf(s, t_inf)
        dt = t - s['ore']
        k0 = s['dose'] / ti
        dur = np.clip(dt, 0, ti)
        rest = np.clip(dt - ti, 0, None)
        c = np.zeros_like(t)
        for wi, ai in zip(w, coef):
            c += (k0 * ai / -wi) * -np.expm1(wi * dur) * np.exp(wi * rest)
        C += np.where(dt > 0, c, 0.0)
    return np.maximum(C, 0.0)


def conc(par, storia, t, t_inf=0.5):
    """par: dict con CL, V1 e opzionalmente Q, V2 (2 cmt) e Q3, V3 (3 cmt)."""
    if par.get('Q', 0) and par.get('V2', 0):
        if par.get('Q3', 0) and par.get('V3', 0):
            return conc_3cmt(par['CL'], par['V1'], par['Q'], par['V2'], par['Q3'], par['V3'],
                             storia, t, t_inf)
        return conc_2cmt(par['CL'], par['V1'], par['Q'], par['V2'], storia, t, t_inf)
    return conc_1cmt(par['CL'], par['V1'], storia, t, t_inf)


def emivite(par):
    """Emivite delle fasi (h), dalla più rapida alla terminale."""
    if par.get('Q', 0) and par.get('V2', 0):
        if par.get('Q3', 0) and par.get('V3', 0):
            w, _ = _autovalori_3cmt(par['CL'], par['V1'], par['Q'], par['V2'], par['Q3'], par['V3'])
            return sorted(float(np.log(2) / -x) for x in w)
        k10, k12, k21 = par['CL'] / par['V1'], par['Q'] / par['V1'], par['Q'] / par['V2']
        s_ = k10 + k12 + k21
        d_ = max(s_ ** 2 - 4 * k10 * k21, 0.0)
        a = (s_ + np.sqrt(d_)) / 2
        b = k10 * k21 / a
        return sorted(float(np.log(2) / x) for x in (a, b))
    return [float(np.log(2) * par['V1'] / par['CL'])]


def volume_stazionario(par):
    return par['V1'] + par.get('V2', 0) + par.get('V3', 0)


def metriche_finestra(par, storia, t_inizio, durata=24.0, t_inf=0.5, n=400):
    """
    AUC (trapezi), Cmax, Cmin nella finestra [t_inizio, t_inizio+durata].

    Alla griglia regolare si aggiungono gli istanti in cui la curva ha un angolo: inizio e fine
    di ogni infusione, e l'istante immediatamente precedente ogni dose, dove cade la valle. Senza,
    una valle che cade fra due punti viene letta alta: in un regime con la dose successiva vicina
    al bordo della finestra lo scarto arriva allo 0,3%.
    """
    t_fine = t_inizio + durata
    tg = [np.linspace(t_inizio, t_fine, n)]
    for s in storia:
        ti = _tinf(s, t_inf)
        tg.append(np.array([s['ore'] - 1e-9, s['ore'], s['ore'] + ti]))
    tg = np.unique(np.clip(np.concatenate(tg), t_inizio, t_fine))
    cg = conc(par, storia, tg, t_inf)
    auc = float(np.sum((cg[1:] + cg[:-1]) / 2.0 * np.diff(tg)))
    return auc, float(cg.max()), float(cg.min())


def tempo_sotto_soglia(par, storia, soglia, t_partenza, t_max, passo=0.25, t_inf=0.5):
    """Primo tempo ≥ t_partenza in cui C < soglia (dopo eventuali picchi). None se mai."""
    tg = np.arange(t_partenza, t_max + passo, passo)
    cg = conc(par, storia, tg, t_inf)
    idx = np.where(cg < soglia)[0]
    if len(idx) == 0:
        return None
    i = idx[0]
    if i == 0:
        return float(tg[0])
    lo, hi = tg[i - 1], tg[i]
    for _ in range(40):
        mid = (lo + hi) / 2
        if conc(par, storia, mid, t_inf)[0] >= soglia:
            lo = mid
        else:
            hi = mid
    return float(hi)


def mappa_bayesiana(prior, omega, storia, livelli, sigma_prop, sigma_add=0.0, t_inf=0.5,
                    limiti=(0.05, 10.0), con_avvisi=False, errore='log'):
    """
    MAP con prior log-normali.

    prior: dict tipici {'CL','V1','Q','V2'} (Q/V2 assenti o 0 per 1 cmt; 'Q3','V3' per 3 cmt)
    omega: dict SD su scala log per ciascun parametro; omega 0 = parametro fisso
    sigma_prop: errore residuo proporzionale (SD); sigma_add: additivo (mg/L)
    errore='log' (predefinito): con sigma_add = 0 il residuo è log-normale (esponenziale);
    con sigma_add > 0 si usa l'errore combinato su scala lineare.
    errore='lineare': errore proporzionale (più additivo, se sigma_add > 0) su scala lineare,
    y = f·(1 + ε): è l'errore "proportional" di Monolix e NONMEM.

    Un livello ≤ 0 mg/L solleva ValueError: il valore sotto il limite di
    quantificazione non è gestito (con il residuo log-normale diventerebbe 1e-6 mg/L
    e sposterebbe la stima senza avviso).
    con_avvisi=True: restituisce (parametri, descrizione, avvisi), dove avvisi segnala
    mancata convergenza dell'ottimizzatore e parametri fermi ai limiti.
    """
    bassi = [l for l in livelli if not (l['conc'] > 0)]
    if bassi:
        raise ValueError(
            "Livello di " + ", ".join(f"{l['conc']:g}" for l in bassi) + " mg/L: la stima bayesiana richiede "
            "concentrazioni maggiori di zero. Un valore sotto il limite di quantificazione non è gestito "
            "dal modello: togli la riga oppure riporta il valore misurato.")
    stimati = [k for k in PARAMETRI if omega.get(k, 0) > 0 and prior.get(k, 0) > 0]
    if not livelli or not stimati:
        out = (dict(prior), "Prior di popolazione (nessun livello inserito)")
        return out + ([],) if con_avvisi else out

    t_obs = np.array([l['ore'] for l in livelli], dtype=float)
    y = np.array([max(l['conc'], 1e-6) for l in livelli], dtype=float)
    lp0 = np.array([np.log(prior[k]) for k in stimati])
    om = np.array([omega[k] for k in stimati])

    def unpack(x):
        p = dict(prior)
        for k, v in zip(stimati, x):
            p[k] = float(np.exp(v))
        return p

    def obj(x):
        p = unpack(x)
        pred = np.maximum(conc(p, storia, t_obs, t_inf), 1e-6)
        pen = np.sum(((x - lp0) / om) ** 2)
        if sigma_add > 0 or errore == 'lineare':
            var = (sigma_prop * pred) ** 2 + sigma_add ** 2
            lik = np.sum((y - pred) ** 2 / var + np.log(var))
        else:
            lik = np.sum(((np.log(y) - np.log(pred)) / sigma_prop) ** 2)
        return 0.5 * (pen + lik)

    bnd = [(v + np.log(limiti[0]), v + np.log(limiti[1])) for v in lp0]
    best = None
    for start in (lp0, lp0 + 0.3, lp0 - 0.3):
        r = minimize(obj, start, method='L-BFGS-B', bounds=bnd,
                     options={'maxiter': 3000, 'ftol': 1e-12})
        if best is None or r.fun < best.fun:
            best = r
    p = unpack(best.x)
    n = len(livelli)
    descr = (f"MAP bayesiano su {n} livell{'o' if n == 1 else 'i'}; "
             f"stimati: {', '.join(stimati)}"
             + (f"; fissi al prior: {', '.join(k for k in PARAMETRI if prior.get(k) and k not in stimati)}"
                if any(k not in stimati and prior.get(k) for k in PARAMETRI) else ""))
    p = {k: float(v) for k, v in p.items()}
    if not con_avvisi:
        return p, descr
    avvisi = []
    if not best.success:
        avvisi.append(f"L'ottimizzatore non ha raggiunto la convergenza ({best.message}): "
                      "la stima non è affidabile.")
    nomi = {'CL': "La clearance stimata è ferma", 'V1': "Il volume centrale stimato è fermo",
            'Q': "La clearance intercompartimentale stimata è ferma", 'V2': "Il volume periferico stimato è fermo",
            'Q3': "La clearance verso il compartimento profondo stimata è ferma",
            'V3': "Il volume profondo stimato è fermo"}
    for k, x, (lo, hi) in zip(stimati, best.x, bnd):
        lato = 'inferiore' if x - lo < 1e-6 else ('superiore' if hi - x < 1e-6 else None)
        if lato:
            f = limiti[0] if lato == 'inferiore' else limiti[1]
            avvisi.append(f"{nomi[k]} al limite {lato} ({f:g}× il valore di popolazione): "
                          "i livelli sono incompatibili con il modello. Controlla orari, dosi e unità di misura; "
                          "il risultato non va usato.")
    return p, descr, avvisi


# Oltre 3 deviazioni standard un livello o un parametro non è credibile per il modello. Su 3285 pazienti
# simulati dai modelli dell'app, con livelli corretti, la soglia scatta in 1 caso (0,03%); con 2,5 fino
# all'1,3%. Non è una garanzia sul campione: una valle dieci volte troppo bassa può restare compatibile
# con una clearance alta e non far scattare nulla, soprattutto se è l'unico livello.
SOGLIA_INCOMPATIBILE = 3.0


def incompatibilita(prior, omega, par, storia, livelli, sigma_prop, sigma_add=0.0, t_inf=0.5, errore='log',
                    soglia=SOGLIA_INCOMPATIBILE):
    """
    Segni che i livelli non sono compatibili con il modello, dopo la stima MAP.

    Restituisce (parametri, residui):
    parametri: {'nome', 'rapporto', 'z'} con |ln(individuale/popolazione)|/omega oltre la soglia;
    residui: {'i', 'osservato', 'previsto', 'z'} per i livelli che la stima individuale non riproduce,
    con scarto in unità dell'errore residuo del modello oltre la soglia.
    Servono tutti e due i controlli: dove il volume è fisso (Hirt 2021) o ha un omega stretto
    (Hennig 2008) un campione sbagliato si vede nel residuo e non nel parametro.
    """
    parametri = []
    for k in PARAMETRI:
        if omega.get(k, 0) > 0 and prior.get(k, 0) > 0:
            z = float(np.log(par[k] / prior[k]) / omega[k])
            if abs(z) > soglia:
                parametri.append({'nome': k, 'rapporto': par[k] / prior[k], 'z': z})
    residui = []
    for i, l in enumerate(livelli):
        f = max(float(conc(par, storia, l['ore'], t_inf)[0]), 1e-6)
        if sigma_add > 0 or errore == 'lineare':
            z = (l['conc'] - f) / float(np.sqrt((sigma_prop * f) ** 2 + sigma_add ** 2))
        else:
            z = float(np.log(l['conc'] / f)) / sigma_prop
        if abs(z) > soglia:
            residui.append({'i': i, 'osservato': l['conc'], 'previsto': f, 'z': z})
    return parametri, residui


def omega_da_cv(cv_percent):
    """CV% di una distribuzione log-normale → SD su scala log."""
    c = cv_percent / 100.0
    return float(np.sqrt(np.log(1 + c * c)))

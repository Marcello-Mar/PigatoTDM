"""
Ceftriaxone bayesiano: confronto voce per voce con Hartman 2021 e riproduzione della PTA
pubblicata. Eseguire con:  python -m pytest tests -q
"""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

RADICE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RADICE))

from pigato_bayes import models, renal, rules  # noqa: E402
from pigato_bayes.pk_engine import conc, metriche_finestra  # noqa: E402

H = models.HARTMAN_CEF
PAZIENTE_TIPO = dict(gg=int(2.53 * 365.25), peso=14.0, altezza=93.0)


def _prior(**kw):
    d = dict(sesso='Maschio', crea=None, crrt=False, Sc=0.2, Qef=2.0, **PAZIENTE_TIPO)
    d.update(kw)
    return models.prior_ceftriaxone(d['sesso'], d['gg'], d['peso'], d['altezza'], d['crea'],
                                    d['crrt'], d['Sc'], d['Qef'], egfr=d.get('egfr'))


# ---------------------------------------------------------------- Tabella 2

def test_parametri_tipici_della_tabella_2():
    """Al paziente tipo (14 kg, eGFR al riferimento) i parametri sono quelli stampati."""
    p = _prior()['par']            # senza creatinina: eGFR = riferimento del modello
    assert p['CL'] == pytest.approx(0.708, rel=1e-9)
    assert p['V1'] == pytest.approx(2.8, rel=1e-9)
    assert p['Q'] == pytest.approx(1.77, rel=1e-9)
    assert p['V2'] == pytest.approx(2.9, rel=1e-9)


def test_volume_di_distribuzione_totale_del_paziente_tipo():
    """V1 + V2 a 14 kg riproduce lo 0,407 L/kg che la discussione dell'articolo riporta."""
    p = _prior()['par']
    assert (p['V1'] + p['V2']) / 14.0 == pytest.approx(0.407, abs=0.005)


def test_clearance_per_kg_del_paziente_tipo():
    """La discussione dell'articolo riporta una CL mediana di 0,051 L/kg/h."""
    assert _prior()['par']['CL'] / 14.0 == pytest.approx(0.051, abs=0.002)


def test_esponenti_su_peso_ed_egfr():
    base = _prior(peso=14.0)['par']
    doppio = _prior(peso=28.0)['par']
    assert doppio['CL'] / base['CL'] == pytest.approx(2 ** 0.67, rel=1e-9)
    assert doppio['V1'] / base['V1'] == pytest.approx(2 ** 1.28, rel=1e-9)
    # Q e V2 non sono scalati sul peso: la Tabella 2 non dà equazioni per loro
    assert doppio['Q'] == base['Q'] and doppio['V2'] == base['V2']
    meta = _prior(egfr=H['egfr_ref'] / 2, altezza=None)['par']
    assert meta['CL'] / base['CL'] == pytest.approx(0.5 ** 0.575, rel=1e-9)


def test_iiv_ed_errore_residuo_sono_varianze():
    """
    Prova indipendente dalla simulazione: la Tabella 2 pubblica una matrice a blocco CL-V1 con
    elemento fuori diagonale 0,178. Letti come SD, 0,135 e 0,427 darebbero una matrice non
    definita positiva, quindi sono varianze e lo 0,178 è una covarianza.
    """
    come_sd = np.array([[0.135 ** 2, 0.178], [0.178, 0.427 ** 2]])
    assert np.linalg.det(come_sd) < 0            # impossibile come matrice di covarianza
    come_varianze = np.array([[0.135, 0.178], [0.178, 0.427]])
    assert np.linalg.det(come_varianze) > 0
    correlazione = 0.178 / math.sqrt(0.135 * 0.427)
    assert correlazione == pytest.approx(0.74, abs=0.01)
    om = _prior()['omega']
    assert om['CL'] == pytest.approx(0.135 ** 0.5, rel=1e-9)
    assert om['V1'] == pytest.approx(0.427 ** 0.5, rel=1e-9)
    assert om['Q'] == 0.0 and om['V2'] == 0.0


def test_errore_residuo_proporzionale_su_scala_lineare():
    p = _prior()
    assert p['sigma_prop'] == pytest.approx(0.0596 ** 0.5, rel=1e-9)
    assert p['sigma_add'] == 0.0
    assert p['errore'] == 'lineare'


def test_egfr_con_la_formula_dell_articolo():
    """Schwartz 2012 sulla sola creatinina, con l'esponente sul rapporto altezza/creatinina."""
    assert renal.schwartz_ckid_2012(93.0, 0.40) == pytest.approx(42.3 * (0.93 / 0.40) ** 0.79, rel=1e-12)
    # non è la formula bedside del 2009, che l'app usa altrove
    assert renal.schwartz_ckid_2012(93.0, 0.40) != pytest.approx(renal.schwartz_bedside(93.0, 0.40, 2.53), rel=0.02)
    assert renal.schwartz_ckid_2012(None, 0.4) is None and renal.schwartz_ckid_2012(93.0, None) is None


def test_fuori_popolazione():
    assert _prior(gg=int(20 * 365.25), peso=70.0)['fuori_range'] is True      # età
    assert _prior(gg=20, peso=3.0)['fuori_range'] is True                     # sotto i 29 giorni
    assert _prior(peso=90.0)['fuori_range'] is True                           # peso
    assert _prior()['fuori_range'] is False


def test_crrt_aggiunge_la_clearance_extracorporea():
    base = _prior()['par']['CL']
    con = _prior(crrt=True, Sc=0.2, Qef=2.0)
    assert con['par']['CL'] == pytest.approx(base + 0.4, rel=1e-9)
    assert any('estrapolazione' in n for n in con['note'])


# ---------------------------------------------------------------- legame proteico

def test_la_libera_usa_una_sola_equazione_in_tutta_app():
    """
    La libera del ceftriaxone viene dall'equazione di Tang 2026 in rules.LEGAME, la stessa del
    referto, non da quella interna al modello di Hartman: il legame non entra nella stima, che è
    tutta sulla concentrazione totale.
    """
    m = rules.LEGAME['ceftriaxone']
    assert (m['bmax'], m['alb_rif'], m['kd'], m['exp']) == (285.8, 45.0, 15.5, 1.0)
    cu, fu, alb, assunta = rules.concentrazione_libera(60.0, 30.0, 'ceftriaxone')
    assert cu == pytest.approx(6.11, abs=0.02)
    assert assunta is False and alb == 30.0
    # inverso coerente: dalla libera si torna alla totale
    assert rules.totale_per_libera(cu, 30.0, 'ceftriaxone') == pytest.approx(60.0, rel=1e-9)


def test_frazione_libera_cresce_con_la_concentrazione_e_con_ipoalbuminemia():
    _, fu_bassa, _, _ = rules.concentrazione_libera(10.0, 30.0, 'ceftriaxone')
    _, fu_alta, _, _ = rules.concentrazione_libera(200.0, 30.0, 'ceftriaxone')
    assert fu_alta > fu_bassa                       # legame saturabile
    _, fu_alb_bassa, _, _ = rules.concentrazione_libera(60.0, 20.0, 'ceftriaxone')
    _, fu_alb_alta, _, _ = rules.concentrazione_libera(60.0, 40.0, 'ceftriaxone')
    assert fu_alb_bassa > fu_alb_alta


# ---------------------------------------------------------------- PTA pubblicata

def _pta(dose_mgkg, tau, binding, n=60000, seme=20261229):
    """
    Figura 3 di Hartman 2021: resample della coorte con eGFR fissato a 85,22 e albumina a 27 g/L,
    valle libera allo stato stazionario, target 100% fT > MIC. Il peso è una log-normale
    calibrata su mediana 14 kg e IQR 8,3-32,2 della Tabella 1, troncata al campo 3,8-75 kg: i
    45 pesi individuali non sono pubblicati, quindi la coorte è ricostruita, non ripresa.
    """
    rng = np.random.default_rng(seme)
    sd_log = (math.log(32.2) - math.log(8.3)) / 1.3490
    wt = np.clip(np.exp(rng.normal(math.log(14.0), sd_log, n)), 3.8, 75.0)
    eta = rng.multivariate_normal([0, 0], [[0.135, 0.178], [0.178, 0.427]], n)
    CL = 0.708 * (wt / 14.0) ** 0.67 * np.exp(eta[:, 0])
    V1 = 2.8 * (wt / 14.0) ** 1.28 * np.exp(eta[:, 1])
    dose = np.minimum(dose_mgkg * wt, 4000.0)
    ndose = int(round(72.0 / tau))
    storia = [{'ore': i * tau, 'dose': 1.0, 'tinf': 0.5} for i in range(ndose)]
    ct = np.array([conc({'CL': cl, 'V1': v1, 'Q': 1.77, 'V2': 2.9}, storia, 72.0, 0.5)[0]
                   for cl, v1 in zip(CL, V1)]) * dose
    if binding == 'hartman':
        bmax, kd = 223.0, 30.3          # albumina 27 = riferimento di Hartman
    else:
        bmax, kd = 285.8 * (27.0 / 45.0), 15.5
    a = ct - bmax - kd
    cu = 0.5 * (a + np.sqrt(a * a + 4 * kd * ct))
    return 100 * np.mean(cu > 0.5), 100 * np.mean(cu > 2.0)


@pytest.mark.parametrize("dose,tau,atteso05,atteso20", [
    (100, 24.0, 96.8, 60.8),
    (80, 24.0, 94.6, 51.3),
    (50, 24.0, 86.5, 29.9),
    (50, 12.0, 99.9, 93.4),
])
def test_riproduce_la_pta_pubblicata(dose, tau, atteso05, atteso20):
    """
    Con il legame di Hartman la Figura 3 si riproduce entro 1 punto a MIC 0,5 mg/L e entro 6 punti
    a MIC 2,0 mg/L, dove lo scarto misurato è 2,2 / 3,7 / 5,0 / 1,0 punti per i quattro regimi.
    Lo scarto residuo resta perché i 45 pesi individuali non sono pubblicati e la coorte è
    ricostruita da mediana e IQR: non è corretto.
    """
    p05, p20 = _pta(dose, tau, 'hartman')
    assert p05 == pytest.approx(atteso05, abs=1.0)
    assert p20 == pytest.approx(atteso20, abs=6.0)


def test_la_pta_con_il_legame_dell_app_e_piu_bassa():
    """
    L'app usa l'equazione di Tang 2026, che dà una libera più bassa alle valli: la copertura
    calcolata risulta inferiore a quella stampata nell'articolo. Lo scarto è dichiarato in
    VERIFICA e nelle note del modello.
    """
    p05_h, p20_h = _pta(100, 24.0, 'hartman')
    p05_a, p20_a = _pta(100, 24.0, 'app')
    assert p05_a < p05_h and p20_a < p20_h
    assert p05_a == pytest.approx(92.7, abs=1.5)
    assert p20_a == pytest.approx(41.1, abs=2.5)


def test_le_varianze_lette_come_sd_non_riproducono_la_pta():
    """Controprova della lettura varianza/SD, indipendente dall'argomento sulla matrice."""
    rng = np.random.default_rng(20261229)
    n = 60000
    sd_log = (math.log(32.2) - math.log(8.3)) / 1.3490
    wt = np.clip(np.exp(rng.normal(math.log(14.0), sd_log, n)), 3.8, 75.0)
    eta = rng.multivariate_normal([0, 0], [[0.135 ** 2, 0.0], [0.0, 0.427 ** 2]], n)
    CL = 0.708 * (wt / 14.0) ** 0.67 * np.exp(eta[:, 0])
    V1 = 2.8 * (wt / 14.0) ** 1.28 * np.exp(eta[:, 1])
    storia = [{'ore': i * 24.0, 'dose': 1.0, 'tinf': 0.5} for i in range(3)]
    ct = np.array([conc({'CL': cl, 'V1': v1, 'Q': 1.77, 'V2': 2.9}, storia, 72.0, 0.5)[0]
                   for cl, v1 in zip(CL, V1)]) * np.minimum(100 * wt, 4000.0)
    a = ct - 223.0 - 30.3
    cu = 0.5 * (a + np.sqrt(a * a + 4 * 30.3 * ct))
    p05 = 100 * np.mean(cu > 0.5)
    assert p05 > 98.5                                  # pubblicato 96,8
    assert abs(p05 - 96.8) > 1.5


def test_albumina_obbligatoria_nel_pannello_ceftriaxone():
    """
    Senza albumina il pannello non propone nulla (scelta di Marcello del 30/12/2026). Prima
    l'interfaccia dichiarava di assumere 2,7 g/dL ma il codice passava None e ricadeva su
    alb_rif = 45 g/L, cioè 4,5 g/dL: due assunzioni diverse, e il testo era quello sbagliato.
    """
    from streamlit.testing.v1 import AppTest
    from test_bayes import CASI, _harness, _sblocca     # noqa: E402

    caso = list(CASI['cef_bambino_critico'])
    assert caso[-1] == 2.7                              # l'albumina è l'ultimo campo del caso
    senza = list(caso)
    senza[-1] = None
    at = AppTest.from_function(_harness, args=(str(RADICE), *senza), default_timeout=120)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    _sblocca(at)
    assert any("Albumina obbligatoria" in w.value for w in at.warning)
    assert not [c.value for c in at.code if 'Proposta' in c.value]
    # e nessun testo deve dichiarare un'albumina assunta
    testi = " ".join([w.value for w in at.warning] + [c.value for c in at.caption])
    assert "2,7 g/dL" not in testi and "assunta" not in testi


def test_l_albumina_assunta_sposterebbe_la_dose_di_una_volta_e_mezza():
    """
    Il motivo per cui l'albumina non si assume: fra la mediana PICU di Hartman (2,7 g/dL) e
    l'albumina di riferimento dell'equazione di Tang (4,5 g/dL) la totale che serve a
    raggiungere il bersaglio, e quindi la dose proposta, cambia di circa 1,6 volte.
    """
    bersaglio = 4.0 * 1.0                               # valle libera ≥ 4 × MIC, MIC 1 mg/L
    ct_27 = rules.totale_per_libera(bersaglio, 27.0, 'ceftriaxone')
    ct_45 = rules.totale_per_libera(bersaglio, 45.0, 'ceftriaxone')
    assert ct_27 == pytest.approx(39.2, abs=0.2)
    assert ct_45 == pytest.approx(62.6, abs=0.2)
    assert 1.55 < ct_45 / ct_27 < 1.65

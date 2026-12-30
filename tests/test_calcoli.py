"""
Verifica numerica contro valori calcolati a mano o noti dalle fonti.
Eseguire con:  python -m pytest tests -q
"""

import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from pigato_bayes import models, pk_engine as pk, renal, rules  # noqa: E402

approx = pytest.approx


# ------------------------------------------------------------------ rene
def test_schwartz_e_ckid():
    assert renal.schwartz_bedside(140, 0.5, 10) == approx(0.413 * 140 / 0.5)
    k = 39.0 * 1.008 ** (10 - 12)                     # maschio < 12 anni
    assert renal.ckid_u25(140, 0.5, 10, "Maschio") == approx(k * 1.40 / 0.5)
    assert renal.ckid_u25(165, 0.8, 15, "Femmina") == approx(36.1 * 1.023 ** 3 * 1.65 / 0.8)
    assert renal.ckid_u25(180, 1.0, 20, "Maschio") == approx(50.8 * 1.80)
    assert renal.schwartz_neonatale(50, 0.4, 0.1) == approx(0.31 * 50 / 0.4)


def test_pretermine_wilhelm_bals():
    # 2,32 × peso(g)^0,64 / creatinina(µmol/L)^0,62; inulina misurata nei pretermine dello studio:
    # mediana 18,8, intervallo interquartile 15,3–25,0
    v = renal.pretermine_peso_creatinina(1.2, 0.8, 29)
    assert v == approx(2.32 * 1200 ** 0.64 / 70.72 ** 0.62)
    assert 15 < v < 25
    assert renal.pretermine_peso_creatinina(3.0, 0.8, 37) is None


def test_formule_neonatali_oltre_28_giorni_avvisano():
    def avviso(giorni, eg=None):
        r = renal.egfr_scelta(giorni / 365.25, "Maschio", 3.0, 50, 0.5, eg)
        return any("estrapolazione" in a for a in r['avvisi'])
    assert not avviso(10) and not avviso(10, 30)
    assert avviso(60) and avviso(60, 30)


def test_formula_di_ripiego_dichiarata():
    r = renal.egfr_scelta(20, "Maschio", 70, None, 1.0)       # senza altezza CKiD U25 non si calcola
    assert r['chiave'] == "ckdepi" and "usata CKD-EPI 2021" in r['nota']


def test_funzione_renale_descritta_solo_dai_2_anni():
    assert "gravemente" in rules.descrivi_rene(20, 10)
    assert "attesi per l'età" in rules.descrivi_rene(20, 0.02)


def test_ckd_epi_2021_valori_noti():
    # Inker 2021: uomo 50 anni, Scr 1,0 → ~92; donna 50 anni, Scr 0,7 → ~105
    assert renal.ckd_epi_2021(50, 1.0, "Maschio") == approx(91.7, abs=0.5)
    assert renal.ckd_epi_2021(50, 0.7, "Femmina") == approx(105.3, abs=0.5)
    assert renal.ckd_epi_2021(17, 1.0, "Maschio") is None


def test_cockcroft_gault():
    assert renal.cockcroft_gault(60, 70, 1.0, "Maschio") == approx(80 * 70 / 72)
    assert renal.cockcroft_gault(60, 70, 1.0, "Femmina") == approx(80 * 70 / 72 * 0.85)


def test_formula_per_eta():
    assert renal.formula_raccomandata(0.05)[0] == "neonatale"
    assert renal.formula_raccomandata(0.5, eg_sett=32)[0] == "pretermine"
    assert renal.formula_raccomandata(10)[0] == "ckid"
    assert renal.formula_raccomandata(40)[0] == "ckdepi"
    eg = renal.egfr_scelta(10, "Maschio", 32, 140, 0.5)
    assert eg['chiave'] == "ckid"
    assert eg['assoluta'] == approx(eg['valore'] * math.sqrt(32 * 140 / 3600) / 1.73)


def test_ffm_e_creatinina_attesa():
    bmi = 70 / 1.75 ** 2
    assert renal.ffm(70, 175, 40, "Maschio") == approx(9270 * 70 / (6680 + 216 * bmi))
    assert renal.ffm(70, 175, 40, "Femmina") == approx(9270 * 70 / (8780 + 244 * bmi))
    # a 18 anni il fattore pediatrico di Al-Sallami tende a 1 (maschio)
    assert renal.ffm(70, 175, 17.99, "Maschio") == approx(renal.ffm(70, 175, 18, "Maschio"), rel=0.02)
    assert renal.creatinina_attesa_umol(1, "Maschio") == approx(-2.37330 + 23.93581, abs=1e-6)
    assert renal.creatinina_attesa_umol(30, "Femmina") == 69.5


# ------------------------------------------------------------------ motore PK
def test_1cmt_infusione_analitica():
    CL, V, D, ti = 5.0, 20.0, 100.0, 1.0
    ke = CL / V
    c_fine = D / ti / CL * (1 - math.exp(-ke * ti))
    st = [{'ore': 0, 'dose': D, 'tinf': ti}]
    assert pk.conc_1cmt(CL, V, st, 1.0)[0] == approx(c_fine)
    assert pk.conc_1cmt(CL, V, st, 5.0)[0] == approx(c_fine * math.exp(-ke * 4))
    assert pk.conc_1cmt(CL, V, st, 0.0)[0] == 0.0


def test_auc_infinito_uguale_dose_su_cl():
    st = [{'ore': 0, 'dose': 500, 'tinf': 0.5}]
    for par in ({'CL': 2.0, 'V1': 15.0}, {'CL': 2.0, 'V1': 10.0, 'Q': 3.0, 'V2': 25.0}):
        t = np.linspace(0, 400, 200001)
        c = pk.conc(par, st, t, 0.5)
        assert np.trapezoid(c, t) == approx(500 / 2.0, rel=1e-3)


def test_2cmt_continuo_con_1cmt_quando_q_tende_a_zero():
    st = [{'ore': 0, 'dose': 100, 'tinf': 1}]
    a = pk.conc_2cmt(3.0, 12.0, 1e-7, 30.0, st, [0.5, 4, 10])
    b = pk.conc_1cmt(3.0, 12.0, st, [0.5, 4, 10])
    assert a == approx(b, rel=1e-4)


def test_sovrapposizione_stato_stazionario():
    CL, V, D, tau, ti = 4.0, 20.0, 200.0, 12.0, 1.0
    ke = CL / V
    st = [{'ore': i * tau, 'dose': D, 'tinf': ti} for i in range(40)]
    t = 39 * tau + ti
    css_max = D / ti / CL * (1 - math.exp(-ke * ti)) / (1 - math.exp(-ke * tau))
    assert pk.conc_1cmt(CL, V, st, t)[0] == approx(css_max, rel=1e-6)
    auc, cmax, cmin = pk.metriche_finestra({'CL': CL, 'V1': V}, st, 39 * tau, tau, ti, n=4000)
    assert auc == approx(D / CL, rel=1e-3)


def test_omega_da_cv():
    assert pk.omega_da_cv(30) == approx(math.sqrt(math.log(1.09)))


def test_map_senza_livelli_restituisce_prior():
    prior = {'CL': 2.0, 'V1': 10.0}
    p, _ = pk.mappa_bayesiana(prior, {'CL': 0.3, 'V1': 0.3}, [{'ore': 0, 'dose': 100}], [], 0.1)
    assert p == prior


def test_map_recupera_parametri_veri():
    vero = {'CL': 4.0, 'V1': 12.0}
    st = [{'ore': i * 24, 'dose': 300, 'tinf': 0.5} for i in range(3)]
    t_obs = [49.0, 52.0, 58.0, 66.0]
    liv = [{'ore': t, 'conc': float(pk.conc(vero, st, t)[0])} for t in t_obs]
    p, _ = pk.mappa_bayesiana({'CL': 2.0, 'V1': 15.0}, {'CL': 0.5, 'V1': 0.5}, st, liv, 0.01)
    assert p['CL'] == approx(4.0, rel=0.02)
    assert p['V1'] == approx(12.0, rel=0.05)


def test_map_un_livello_si_sposta_nella_direzione_giusta():
    prior = {'CL': 3.0, 'V1': 15.0}
    st = [{'ore': 0, 'dose': 300, 'tinf': 0.5}]
    c_prior = float(pk.conc(prior, st, 10)[0])
    p_alto, _ = pk.mappa_bayesiana(prior, {'CL': 0.3, 'V1': 0.2}, st, [{'ore': 10, 'conc': 2 * c_prior}], 0.2)
    p_basso, _ = pk.mappa_bayesiana(prior, {'CL': 0.3, 'V1': 0.2}, st, [{'ore': 10, 'conc': 0.5 * c_prior}], 0.2)
    assert p_alto['CL'] < prior['CL'] < p_basso['CL']


def test_tempo_sotto_soglia_analitico():
    CL, V = 1.0, 10.0
    st = [{'ore': 0, 'dose': 100, 'tinf': 0.01}]
    c0 = float(pk.conc_1cmt(CL, V, st, 0.01)[0])
    atteso = 0.01 + math.log(c0 / 2.0) / (CL / V)
    t = pk.tempo_sotto_soglia({'CL': CL, 'V1': V}, st, 2.0, 0.5, 200, passo=0.5, t_inf=0.01)
    assert t == approx(atteso, abs=1e-3)


# ------------------------------------------------------------------ modelli di popolazione
def test_prior_ai_valori_di_riferimento():
    # Soraluce: ClCr CG = 49 → CL = CLNR + θ
    eta = 140 - 49 * 72 / 70                      # età che dà CG 49 con 70 kg, Scr 1
    pr = models.prior_dapto("Maschio", eta * 365.25, 70, 1.0, False, 0, 0, "Nessuna")
    assert pr['par']['CL'] == approx(0.160 + 0.367, rel=1e-3)
    assert pr['par']['V1'] == 12.30
    # Wei 2–6 anni: 20 mL/h/kg
    pr = models.prior_dapto("Maschio", 4 * 365.25, 16, 0.3, False, 0, 0, "Nessuna")
    assert pr['par']['CL'] == approx(0.020 * 16)
    # Hirt: 20 kg, eGFR 199, 7,3 anni → 9,07 L/h
    pr = models.prior_cipro("Maschio", 7.3 * 365.25, 20, 0.4, False, 0, 0, egfr=199,
                            modello=models.CIPRO_MODELLI[0])
    assert pr['par']['CL'] == approx(9.07, rel=1e-6)
    assert pr['par']['V1'] == approx(26.5)
    # Rajagopalan: 70 kg, 2,5 anni → 30,3 L/h
    pr = models.prior_cipro("Maschio", 2.5 * 365.25, 70, 0.4, False, 0, 0, egfr=None,
                            modello=models.CIPRO_MODELLI[1])
    assert pr['par']['CL'] == approx(30.3)
    # Forrest: CLT = (0,00145·CLCR + 0,167)·peso
    pr = models.prior_cipro("Maschio", 50 * 365.25, 70, 1.0, False, 0, 0, altezza=175, egfr=100,
                            modello=models.CIPRO_MODELLI[2])
    assert pr['par']['CL'] == approx((0.145 + 0.167) * 70)
    # dalbavancina, 70 kg = valori tipici
    for nome, m in models.DALBA_MODELLI.items():
        pr = models.prior_dalba(70, nome)
        assert pr['par']['CL'] == approx(m['CL'])
        assert pr['par']['V2'] == approx(m['V2'])


def test_llanos_paez_adulto_tipico():
    # FFM 70 kg, PMA molto alta, creatinina = attesa → CL = 5,77 × 1,12
    gg = 40 * 365.25
    eta = 40
    # cerca peso/altezza con FFM ≈ 70 per il maschio adulto
    peso, alt = 90.0, 190.0
    f = renal.ffm(peso, alt, eta, "Maschio")
    scr = renal.creatinina_attesa_umol(eta, "Maschio") / renal.MGDL_TO_UMOL
    par, _, _ = models._llanos_paez(gg, peso, alt, scr, "Maschio", None)
    pma = renal.pma_settimane(gg)
    mat = pma ** 3.33 / (55.4 ** 3.33 + pma ** 3.33)
    assert par['CL'] == approx(5.77 * 1.12 * (f / 70) ** 0.75 * mat, rel=1e-9)
    assert par['V1'] == approx(21.6 * f / 70)


def test_alhadab_hennig_70kg():
    pr = models.prior_amino('Amikacina', models.AMINO_MODELLI['Amikacina'][0], "Maschio",
                            10 * 365.25, 70, 170, 0.6, False, 0, 0)
    assert pr['par'] == approx({'CL': 11.1, 'V1': 30.2, 'Q': 4.26, 'V2': 14.9})
    pr = models.prior_amino('Tobramicina', models.AMINO_MODELLI['Tobramicina'][1], "Maschio",
                            10 * 365.25, 70, 170, 0.6, False, 0, 0)
    assert pr['par'] == approx({'CL': 6.37, 'V1': 18.7, 'Q': 0.39, 'V2': 1.32})


def test_crrt_aggiunge_clearance_extracorporea():
    a = models.prior_dapto("Maschio", 50 * 365.25, 70, 1.0, False, 0, 0, "Nessuna")
    b = models.prior_dapto("Maschio", 50 * 365.25, 70, 1.0, True, 0.5, 2.0, "Nessuna")
    assert b['par']['CL'] - a['par']['CL'] == approx(1.0)


def test_tre_compartimenti_contro_integrazione_numerica():
    """La forma chiusa a 3 cmt deve coincidere con l'integrazione delle equazioni differenziali."""
    from scipy.integrate import solve_ivp
    p = models.prior_dalba(70, list(models.DALBA_MODELLI)[0])['par']
    st = [{'ore': 0, 'dose': 1500, 'tinf': 0.5}, {'ore': 168, 'dose': 1500, 'tinf': 1.0},
          {'ore': 500, 'dose': 1000, 'tinf': 3.0}]

    def rhs(t, y):
        inp = sum(d['dose'] / d['tinf'] for d in st if d['ore'] < t <= d['ore'] + d['tinf'])
        c1 = y[0] / p['V1']
        return [inp - (p['CL'] + p['Q'] + p['Q3']) * c1 + p['Q'] * y[1] / p['V2'] + p['Q3'] * y[2] / p['V3'],
                p['Q'] * c1 - p['Q'] * y[1] / p['V2'],
                p['Q3'] * c1 - p['Q3'] * y[2] / p['V3']]

    tg = [0.25, 0.5, 6.0, 24.0, 169.0, 336.0, 1000.0, 2400.0]
    num = solve_ivp(rhs, [0, 2500], [0, 0, 0], t_eval=tg, rtol=1e-11, atol=1e-13,
                    max_step=0.25).y[0] / p['V1']
    assert pk.conc(p, st, tg) == approx(num, rel=1e-6)
    # AUC all'infinito = dose / CL
    auc, _, _ = pk.metriche_finestra(p, st[:1], 0, 40000, 0.5, n=400000)
    assert auc == approx(1500 / p['CL'], rel=1e-5)
    # Q3 = 0 riporta a 2 compartimenti
    assert pk.conc({**p, 'Q3': 0}, st, tg) == approx(pk.conc_2cmt(p['CL'], p['V1'], p['Q'], p['V2'], st, tg))


def test_modello_mariani_tabella_2():
    """Parametri e emivite del modello finale (tabella 2 della bozza, riferimento 70 kg)."""
    pr = models.prior_dalba(70, list(models.DALBA_MODELLI)[0])
    assert pr['par'] == approx({'CL': 0.0352, 'V1': 2.68, 'Q': 1.02, 'V2': 5.13,
                                'Q3': 0.00786, 'V3': 7.45})
    assert pr['omega'] == approx({'CL': 0.277, 'V1': 0.480})
    assert pr['sigma_prop'] == approx(0.327)
    assert pk.volume_stazionario(pr['par']) == approx(15.26, abs=0.01)
    t_rapida, t_media, t_term = pk.emivite(pr['par'])
    assert t_rapida == approx(1.2, abs=0.05)
    assert t_media / 24 == approx(5.1, abs=0.05)
    assert t_term / 24 == approx(34.9, abs=0.05)
    # allometria: 10 kg
    p10 = models.prior_dalba(10, list(models.DALBA_MODELLI)[0])['par']
    assert p10['CL'] == approx(0.0352 * (10 / 70) ** 0.75)
    assert p10['V3'] == approx(7.45 * 10 / 70)
    assert pk.emivite(p10)[-1] / 24 == approx(21.4, abs=0.1)     # 21,4 giorni a 10 kg


def test_soglie_dalbavancina():
    assert models.dalba_soglia_auc(111.1, 0.25, 0.07) == approx(16.53, abs=0.01)
    assert models.dalba_soglia_4xmic(0.25, 0.07) == approx(14.29, abs=0.01)


# ------------------------------------------------------------------ regole del referto
@pytest.mark.parametrize("r,az,pct", [(1.9, 'AUMENTA', 50), (3.9, 'AUMENTA', 25), (4.0, 'MANTIENI', 0),
                                      (7.99, 'MANTIENI', 0), (9.0, 'RIDUCI', -25), (12, 'RIDUCI', -50)])
def test_fasce_ecpa(r, az, pct):
    assert rules.classifica_fasce(r, rules.FASCE_CSS) == (az, pct)


def test_sawchuk_zaske_contro_simulazione():
    CL, V, D, tau, ti = 6.0, 20.0, 1000.0, 12.0, 1.0
    par = {'CL': CL, 'V1': V}
    st = [{'ore': i * tau, 'dose': D, 'tinf': ti} for i in range(30)]
    t0 = 29 * tau
    t1, t2 = 2.0, 11.5
    c1, c2 = (float(pk.conc(par, st, t0 + t)[0]) for t in (t1, t2))
    auc24, cmax, cmin, ke = rules.auc_da_due_livelli(c1, t1, c2, t2, tau, ti)
    assert ke == approx(CL / V)
    assert cmax == approx(float(pk.conc(par, st, t0 + ti)[0]), rel=1e-6)
    assert auc24 == approx(D / CL * 24 / tau, rel=0.01)


def test_auc_non_calcolata_se_il_picco_e_in_infusione():
    assert rules.auc_da_due_livelli(30, 0.5, 10, 11.5, 12, 1.0) is None
    assert rules.auc_da_due_livelli(30, 1.0, 10, 11.5, 12, 1.0) is not None


def test_arrotonda_dose():
    assert rules.arrotonda_dose(16100) == 16000
    assert rules.arrotonda_dose(1130) == 1100
    assert rules.arrotonda_dose(2250) == 2250
    # una variazione proposta del 25% non deve discostarsi di più del 6% una volta arrotondata
    for dose in range(200, 20001, 50):
        for pct in (-50, -25, 25, 50):
            nuova = rules.arrotonda_dose(dose * (1 + pct / 100))
            assert abs(nuova / (dose * (1 + pct / 100)) - 1) < 0.06, (dose, pct, nuova)
    assert rules.arrotonda_dose(612) == 600
    assert rules.arrotonda_dose(73) == 75


def test_regole_coerenti_con_tdm_data():
    """Le fasce di azione devono seguire le regole 'dec'/'inc' di tdm_targets.json."""
    tei = rules.REGOLE['teicoplanin']['fasce']
    assert rules.classifica_fasce(32, tei)[0] == 'SOSPENDI'          # "If Cmin >30: hold"
    assert rules.classifica_fasce(8, tei)[0] == 'AUMENTA'            # "If Cmin <10: increase"
    lzd = rules.REGOLE['linezolid']['fasce']
    assert rules.classifica_fasce(0.5, lzd) == ('AUMENTA', 50)
    assert rules.classifica_fasce(10, lzd) == ('RIDUCI', -25)
    assert rules.classifica_fasce(16, lzd) == ('RIDUCI', -50)
    assert rules.REGOLE['levofloxacin']['valle_max'] == 2          # "Space to q36–48h if Cmin > 2"


# ------------------------------------------------------------------ cistatina C
def test_ckid_u25_cistatina_pierce_tabella2():
    c = renal.ckid_u25_cys
    assert c(1.0, 15, "Maschio") == approx(87.2)
    assert c(1.0, 1, "Maschio") == approx(87.2 * 1.011 ** -14)          # ≈ 74,8 nel testo
    assert c(1.0, 1, "Maschio") == approx(74.8, abs=0.1)
    assert c(1.0, 18, "Maschio") == approx(77.1, abs=0.1)              # 87,2 × 0,960³
    assert c(1.0, 20, "Maschio") == approx(77.1)
    assert c(1.0, 12, "Femmina") == approx(79.9)
    assert c(1.0, 1, "Femmina") == approx(76.5, abs=0.1)
    assert c(1.0, 18, "Femmina") == approx(68.3, abs=0.1)
    assert c(2.0, 15, "Maschio") == approx(87.2 / 2)
    assert c(1.0, 0.5, "Maschio") is None


def test_ckd_epi_cistatina_2012():
    assert renal.ckd_epi_cys_2012(0.8, 40, "Maschio") == approx(133 * 0.996 ** 40)
    assert renal.ckd_epi_cys_2012(1.6, 40, "Femmina") == approx(133 * 2 ** -1.328 * 0.996 ** 40 * 0.932)
    assert renal.ckd_epi_cys_2012(0.6, 60, "Maschio") == approx(133 * 0.75 ** -0.499 * 0.996 ** 60)


def test_massa_muscolare_ridotta_usa_la_cistatina():
    # 12 anni, creatinina 0,20 (muscolo scarso): la creatinina dà ~270, la cistatina ~94
    eg = renal.egfr_scelta(12, "Maschio", 25, 140, 0.20, cys_mgl=0.9, muscolo_ridotto=True)
    assert eg['chiave'] == 'ckid_cys' and eg['valore'] == approx(renal.ckid_u25_cys(0.9, 12, "Maschio"))
    assert eg['tutte']['ckid'] > 2.5 * eg['valore']
    # la creatinina equivalente ridà, con CKiD U25 a creatinina, lo stesso eGFR
    assert renal.ckid_u25(140, eg['crea_modelli'], 12, "Maschio") == approx(eg['valore'], rel=1e-6)
    # senza la casella si resta sulla creatinina, anche se la cistatina c'è
    eg2 = renal.egfr_scelta(12, "Maschio", 25, 140, 0.20, cys_mgl=0.9)
    assert eg2['chiave'] == 'ckid' and eg2['crea_modelli'] == 0.20 and 'ckid_cys' in eg2['tutte']
    # massa ridotta senza cistatina: avviso, nessuna correzione
    eg3 = renal.egfr_scelta(12, "Maschio", 25, 140, 0.20, muscolo_ridotto=True)
    assert eg3['chiave'] == 'ckid' and any('cistatina' in a for a in eg3['avvisi'])
    # glucocorticoidi: avviso di sottostima solo se la stima è da cistatina
    eg4 = renal.egfr_scelta(12, "Maschio", 25, 140, 0.20, None, 0.9, True, True)
    assert any('Glucocorticoidi' in a for a in eg4['avvisi'])
    # adulto > 25 anni: CKD-EPI 2012 a cistatina, creatinina equivalente su CKD-EPI 2021
    eg5 = renal.egfr_scelta(40, "Femmina", 45, 160, 0.3, cys_mgl=1.1, muscolo_ridotto=True)
    assert eg5['chiave'] == 'ckdepi_cys'
    assert renal.ckd_epi_2021(40, eg5['crea_modelli'], "Femmina") == approx(eg5['valore'], rel=1e-6)
    # sotto 1 anno: nessuna formula a cistatina
    eg6 = renal.egfr_scelta(0.5, "Maschio", 7, 65, 0.15, cys_mgl=1.2, muscolo_ridotto=True)
    assert eg6['chiave'] == 'neonatale' and any('1 anno' in a for a in eg6['avvisi'])


def test_fattore_renale_daptomicina_dvorchik():
    """Dvorchik 2004: CL = 0,807 + 0,0514·(CrCl − 91,2)/10 L/h; dialisi 0,269 L/h."""
    cl = lambda crcl: 0.807 + 0.0514 * (crcl - 91.2) / 10
    assert models.fattore_renale_dapto(0, 100.0) == pytest.approx(cl(0) / cl(100), rel=2e-3)
    assert models.fattore_renale_dapto(100, 100.0) == 1.0
    assert models.fattore_renale_dapto(150, 100.0) == 1.0          # mai sopra 1
    assert models.fattore_renale_dapto(50, 100.0, dialisi=True) == pytest.approx(0.269 / cl(100), rel=2e-3)
    # il fattore è il rapporto fra la retta di Dvorchik all'eGFR del paziente e a quello atteso
    for eg in (15, 30, 45, 60, 90):
        assert models.fattore_renale_dapto(eg, 100.0) == pytest.approx(cl(eg) / cl(100), rel=1e-12)


def test_daptomicina_lattanti_cohen_wolkowiez():
    """Sotto i 120 giorni valgono i dati osservati di Cohen-Wolkowiez 2012, non Wei."""
    pr = models.prior_dapto('Maschio', 30, 3.2, 0.5, False, 0, 0, 'Nessuna', egfr=40)
    assert 'Cohen-Wolkowiez' in pr['nome']
    assert pr['par']['CL'] == pytest.approx(0.021 * 3.2, rel=1e-9)   # 21 mL/h/kg
    assert pr['par']['V1'] == pytest.approx(0.21 * 3.2, rel=1e-9)
    assert pr['t_inf'] == 1.0                                        # infusione di 60 min
    # a 120 giorni esatti si passa a Wei
    assert 'Wei' in models.prior_dapto('Maschio', 120, 5.0, 0.3, False, 0, 0, 'Nessuna', egfr=60)['nome']


def test_daptomicina_riferimento_renale_per_eta():
    """Una funzione renale normale per l'età non riduce la clearance del lattante."""
    # Serie empirica di Rhodin 2009 (massa magra, esponente 0,632): i tre parametri sono quelli
    # della sua Tabella 2 e non vanno mescolati con la serie teorica (121 / 47,7 / 3,40 su NFM)
    assert (renal.GFR_MATURO, renal.GFR_PMA50, renal.GFR_HILL) == (112.0, 55.4, 3.33)
    assert renal.GFR_ESPONENTE == 0.632
    # senza peso, altezza e sesso la massa magra non si calcola
    assert renal.egfr_atteso_eta(0) is None
    assert renal.egfr_atteso_eta(365, 40, 10.0, 75) is None
    assert renal.gfr_maturo_70kg(3652) == pytest.approx(112.0, abs=0.5)
    # indicizzato per 1,73 m²: circa 32 nel neonato a termine, 89 a un anno
    assert renal.egfr_atteso_eta(7, 40, 3.5, 50, 'Maschio') == pytest.approx(31.8, abs=1.0)
    assert renal.egfr_atteso_eta(365, 40, 10.0, 75, 'Maschio') == pytest.approx(89.3, abs=1.5)
    # un lattante di un mese con l'eGFR atteso per la sua età non viene corretto
    att = renal.egfr_atteso_eta(30, 40, 3.2, 52, 'Maschio')
    a = models.prior_dapto('Maschio', 30, 3.2, None, False, 0, 0, 'Nessuna',
                           altezza=52, egfr=att)
    b = models.prior_dapto('Maschio', 30, 3.2, None, False, 0, 0, 'Nessuna',
                           altezza=52, egfr=200)
    assert a['par']['CL'] == pytest.approx(b['par']['CL'], rel=1e-9)
    # con un riferimento fisso di 100 sarebbe tagliato di quasi il 40%
    assert models.fattore_renale_dapto(36, 100.0) < 0.70
    assert models.fattore_renale_dapto(att, att) == 1.0
    # senza altezza la correzione continua non si applica e il referto lo dichiara
    senza = models.prior_dapto('Maschio', 30, 3.2, None, False, 0, 0, 'Nessuna', egfr=20)
    assert senza['par']['CL'] == pytest.approx(b['par']['CL'], rel=1e-9)
    assert any('Altezza mancante' in n for n in senza['note'])
    # in dialisi, invece, la riduzione resta anche senza altezza (scala per 70 kg)
    hd = models.prior_dapto('Maschio', 1826, 18.0, 4.0, False, 0, 0, 'Emodialisi (HD)', egfr=10)
    hd_h = models.prior_dapto('Maschio', 1826, 18.0, 4.0, False, 0, 0, 'Emodialisi (HD)',
                              altezza=110, egfr=10)
    nessuna = models.prior_dapto('Maschio', 1826, 18.0, 4.0, False, 0, 0, 'Nessuna',
                                 altezza=110, egfr=200)
    assert hd['par']['CL'] < 0.4 * nessuna['par']['CL']
    assert hd['par']['CL'] < hd_h['par']['CL']        # senza altezza la stima è più prudente
    # lo stesso con una fascia di insufficienza renale dichiarata a mano
    esrd = models.prior_dapto('Maschio', 1826, 18.0, 4.0, False, 0, 0, 'ESRD (GFR <15)')
    assert esrd['par']['CL'] < 0.5 * nessuna['par']['CL']


def test_daptomicina_dialisi_sotto_i_dodici_anni():
    """Sotto i 12 anni il modello di Lim non si applica: resta il fattore della dialisi."""
    base = models.prior_dapto('Maschio', 2922, 24.0, 0.4, False, 0, 0, 'Nessuna',
                              altezza=128, egfr=200)
    hd = models.prior_dapto('Maschio', 2922, 24.0, 4.5, False, 0, 0, 'Emodialisi (HD)',
                            altezza=128, egfr=10)
    f = 0.269 / (0.807 + 0.0514 * (renal.egfr_atteso_eta(2922, 40, 24.0, 128, 'Maschio') - 91.2) / 10)
    assert hd['par']['CL'] == pytest.approx(base['par']['CL'] * f, rel=2e-3)
    assert any('dialisi' in n.lower() for n in hd['note'])


def test_lim_errore_proporzionale_su_scala_lineare():
    """Lim 2021 dichiara "Proportional error, plasma" 8,5%: errore su scala lineare."""
    pr = models.prior_dapto('Maschio', 5113, 45.0, 6.0, False, 0, 0, 'Emodialisi (HD)')
    assert pr['errore'] == 'lineare'
    assert pr['sigma_prop'] == pytest.approx(0.085)
    assert pr['sigma_add'] == 0.0


def test_daptomicina_pediatrica_dichiara_errore_residuo_assunto():
    for gg, peso in ((60, 4.5), (300, 8.5), (2000, 20), (5500, 55)):
        pr = models.prior_dapto('Maschio', gg, peso, 0.4, False, 0, 0, 'Nessuna', altezza=100)
        assert pr['sigma_prop'] == 0.12
        assert any('Errore residuo assunto (0,12' in n for n in pr['note'])
    adulto = models.prior_dapto('Maschio', 15000, 70, 0.9, False, 0, 0, 'Nessuna', altezza=175)
    assert not any('Errore residuo assunto' in n for n in adulto['note'])


def test_volumi_daptomicina_pediatrica_sono_i_vss_pubblicati():
    """Vss di Bradley 2014 (3-24 mesi) e Abdel-Rahman 2008 (2-17 anni)."""
    attesi = {'3-6m': 0.1277, '7-12m': 0.1349, '13-24m': 0.1217,
              '2-6y': 0.13, '7-11y': 0.12, '12-17y': 0.11}
    for banda, v in attesi.items():
        assert models.WEI[banda]['V'] == pytest.approx(v)
    pr = models.prior_dapto('Maschio', 300, 8.5, 0.3, False, 0, 0, 'Nessuna', egfr=90)
    assert pr['par']['V1'] == pytest.approx(0.1349 * 8.5)
    assert any('Vss pubblicato' in n for n in pr['note'])


def test_rajagopalan_riproduce_la_tabella_v():
    """Tabella V: dose EV per AUC 13 mg·h/L per intervallo, calcolata come CL x AUC."""
    tabella = [(0.5, 7.5, 67.1), (2, 12.3, 104.5), (6, 20.5, 181.5),
               (10, 32.3, 294.6), (14, 50.0, 464.3)]
    modello = 'Rajagopalan 2003 — pediatrico 3 mesi–17 anni'
    for eta, peso, dose in tabella:
        pr = models.prior_cipro('Maschio', round(eta * 365.25), peso, 0.4, False, 0, 0,
                                modello=modello)
        assert pr['par']['CL'] * 13.0 == pytest.approx(dose, rel=2e-3)


def test_rajagopalan_iiv_dalle_varianze_pubblicate():
    """Tabella II: il paper dà varianze; gli omega sono le loro radici, non valori assunti."""
    r = models.RAJAGOPALAN
    for k, var in (('CL', 0.0901), ('V1', 0.120), ('Q', 0.165), ('V2', 0.0963)):
        assert r['omega'][k] == pytest.approx(math.sqrt(var), rel=1e-4)
    assert r['sigma_prop'] == pytest.approx(math.sqrt(0.0711), rel=1e-4)
    assert r['sigma_add'] == pytest.approx(math.sqrt(0.00169), rel=1e-4)
    assert r['sigma_prop_orale'] == pytest.approx(math.sqrt(0.166), rel=1e-4)


def test_forrest_riproduce_emivita_e_vbeta_pubblicati():
    """Tabella 2: t1/2β 6,5 h e Vβ 2,0 L/kg; con il Vp stampato (0,51) non tornano."""
    def terminale(vp):
        cl, v1, q = 17.0, 0.69 * 70, 38.0
        a, b, c = cl / v1, q / v1, q / (vp * 70)
        lz = (a + b + c - np.sqrt((a + b + c) ** 2 - 4 * a * c)) / 2
        return np.log(2) / lz, cl / lz / 70
    t, vb = terminale(models.FORREST['Vp'])
    assert t == pytest.approx(6.5, rel=0.11) and vb == pytest.approx(2.0, rel=0.05)
    t, vb = terminale(models.FORREST['Vp_stampato'])
    assert t < 4 and vb < 1.4


def test_soraluce_residuo_e_una_varianza():
    """Lo 0,123 della tabella 3 è una varianza: la SD su scala log è la sua radice."""
    assert models.SORALUCE['sigma_var'] == pytest.approx(0.123)
    assert models.SORALUCE['sigma'] == pytest.approx(0.3507, rel=1e-3)
    pr = models.prior_dapto('Maschio', 6940, 70.0, 0.8, False, 0, 0, 'Nessuna')
    assert pr['sigma_prop'] == pytest.approx(0.3507, rel=1e-3)
    assert pr['sigma_add'] == 0.0
    assert pr.get('errore', 'log') == 'log'


def test_daptomicina_fascia_dichiarata_fa_da_tetto():
    """Con una fascia dichiarata vale il minore fra eGFR calcolato e tetto della fascia."""
    a = models.prior_dapto('Maschio', 2922, 25.0, 1.1, False, 0, 0, 'Grave (GFR 15-30)',
                           altezza=128, egfr=80)
    b = models.prior_dapto('Maschio', 2922, 25.0, 1.1, False, 0, 0, 'Grave (GFR 15-30)',
                           altezza=128, egfr=22)
    assert a['par']['CL'] == pytest.approx(
        models.prior_dapto('Maschio', 2922, 25.0, 1.1, False, 0, 0, 'Nessuna',
                           altezza=128, egfr=30)['par']['CL'], rel=1e-9)
    assert b['par']['CL'] < a['par']['CL']


def test_hirt_calcola_leGFR_con_schwartz_1976():
    """Hirt cita la formula di Schwartz del 1976 (k 0,55), non quella rivista del 2009."""
    assert renal.schwartz_1976(115, 0.4) == pytest.approx(0.55 * 115 / 0.4)
    pr = models.prior_cipro('Maschio', 2920, 20.0, 0.4, False, 0, 0, altezza=115,
                            egfr=renal.schwartz_bedside(115, 0.4, 8.0),
                            modello=models.CIPRO_MODELLI[0])
    atteso = models.HIRT['CL'] * (20 / 20.0) ** 0.75 \
        * (renal.schwartz_1976(115, 0.4) / 199.0) ** models.HIRT['egfr_exp'] \
        * (2920 / 365.25 / 7.3) ** models.HIRT['age_exp']
    assert pr['par']['CL'] == pytest.approx(atteso, rel=1e-9)
    assert any('Schwartz del 1976' in n for n in pr['note'])
    # con la formula rivista la clearance tipica sarebbe più bassa del 9%
    rapporto = (0.413 / 0.55) ** models.HIRT['egfr_exp']
    assert rapporto == pytest.approx(0.908, abs=0.002)


def test_hirt_eGFR_sotto_60_dichiara_lestrapolazione():
    """Nella coorte di Hirt solo 4 bambini avevano eGFR < 60: sotto, è estrapolazione."""
    pr = models.prior_cipro('Maschio', 2920, 20.0, 2.5, False, 0, 0, altezza=115,
                            modello=models.CIPRO_MODELLI[0])
    assert any('estrapolazione' in n for n in pr['note'])


def test_gentamicina_creatinina_sotto_30_umol_sostituita():
    """Llanos-Paez sostituisce una creatinina sotto 30 µmol/L con quella attesa per età."""
    bassa, _, info = models._llanos_paez(365, 10.0, 75, 0.20, 'Maschio', 40)
    attesa, _, _ = models._llanos_paez(365, 10.0, 75,
                                       renal.creatinina_attesa_umol(1.0, 'Maschio') / renal.MGDL_TO_UMOL,
                                       'Maschio', 40)
    assert bassa['CL'] == pytest.approx(attesa['CL'], rel=1e-9)
    # senza la regola il rapporto fra attesa e misurata alzerebbe la clearance del 10%
    scr_att = renal.creatinina_attesa_umol(1.0, 'Maschio')
    senza_regola = bassa['CL'] * (scr_att / (0.20 * renal.MGDL_TO_UMOL)) ** 0.55
    assert senza_regola / bassa['CL'] == pytest.approx(1.11, abs=0.02)
    assert 'sostituita' in info

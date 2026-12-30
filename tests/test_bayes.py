"""
Modulo TDM bayesiana: percorso completo per i 7 farmaci e casi limite.
Eseguire con:  python -m pytest tests -q
"""

import sys
from pathlib import Path

import pytest

RADICE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RADICE))

from pigato_bayes import models, pk_engine as pk  # noqa: E402


def _harness(radice, farmaco, modello, gg, peso, altezza, crea, mic, dosi, livelli, dialisi, crrt, eg_sett,
             fibrosi=False, alb=None):
    import sys
    sys.path.insert(0, radice)
    from datetime import datetime, timedelta
    import streamlit as st
    from pigato_bayes import bayes_page as bp, renal, storage
    st.session_state.setdefault('b_farmaco', farmaco)
    sto = storage.get('bayes')
    sto['codice_paziente'] = 'TEST'
    if 'b_risultati' not in st.session_state:
        t0 = datetime(2026, 11, 20, 8, 0)
        storia = [{'dt': t0 + timedelta(hours=h), 'dose': d, 'tinf': ti} for h, d, ti in dosi]
        liv = [{'dt': t0 + timedelta(hours=h), 'conc': c, 'nota': ''} for h, c in livelli]
        eta = gg / 365.25
        eg = renal.egfr_scelta(eta, 'Maschio', peso, altezza, crea, eg_sett)
        bp._calcola(farmaco, 'TEST', 'Maschio', gg, eta, peso, altezza, crea, eg_sett, eg, mic, crrt, 0.85, 2.0,
                    dialisi, modello, storia, liv, -1, alb, fibrosi)
    R = st.session_state.get('b_risultati')
    if R:
        bp._mostra_risultati(R, sto)


CASI = {
    'genta_10h_bambino': ('Gentamicina', models.AMINO_MODELLI['Gentamicina'][0], 5 * 365, 19.0, 110.0, 0.35, 1.0,
                          [(0, 133, 0.5)], [(10, 1.2)], "Nessuna", False, None),
    'genta_neonato_pretermine': ('Gentamicina', models.AMINO_MODELLI['Gentamicina'][0], 20, 1.6, 42.0, 0.7, 1.0,
                                 [(0, 8, 0.5)], [(10, 3.0)], "Nessuna", False, 30.0),
    'amika_10h': ('Amikacina', models.AMINO_MODELLI['Amikacina'][0], 8 * 365, 25.0, 128.0, 0.4, 4.0,
                  [(0, 500, 0.5)], [(10, 3.5)], "Nessuna", False, None),
    'amika_llanos': ('Amikacina', models.AMINO_MODELLI['Amikacina'][1], 8 * 365, 25.0, 128.0, 0.4, 4.0,
                     [(0, 500, 0.5)], [(10, 3.5)], "Nessuna", False, None),
    'tobra_fc': ('Tobramicina', models.AMINO_MODELLI['Tobramicina'][1], 12 * 365, 38.0, 148.0, 0.5, 1.0,
                 [(0, 380, 0.5)], [(1, 28.0), (10, 2.0)], "Nessuna", False, None),
    'tobra_12a': ('Tobramicina', models.AMINO_MODELLI['Tobramicina'][0], 12 * 365, 38.0, 148.0, 0.5, 1.0,
                  [(0, 380, 0.5)], [(1, 28.0), (10, 2.0)], "Nessuna", False, None),
    'tobra_crrt': ('Tobramicina', models.AMINO_MODELLI['Tobramicina'][0], 12 * 365, 38.0, 148.0, 2.5, 1.0,
                   [(0, 280, 0.5)], [(10, 9.0)], "Nessuna", True, None),
    'dapto_bambino': ('Daptomicina', None, 10 * 365, 30.0, 138.0, 0.45, 0.5,
                      [(0, 300, 0.5), (24, 300, 0.5), (48, 300, 0.5), (72, 300, 0.5)], [(73, 95.0), (95.5, 12.0)],
                      "Nessuna", False, None),
    'dapto_IR_moderata': ('Daptomicina', None, 4 * 365, 16.0, 102.0, 1.1, 1.0,
                          [(0, 160, 1.0), (24, 160, 1.0)], [(47.5, 20.0)], "Moderata (GFR 30-60)", False, None),
    'dapto_HD_adolescente': ('Daptomicina', None, 15 * 365, 45.0, 160.0, 6.0, 1.0,
                             [(0, 300, 0.5), (48, 300, 0.5)], [(47.5, 25.0)], "Emodialisi (HD)", False, None),
    'dapto_adulto': ('Daptomicina', None, 60 * 365, 80.0, 175.0, 1.0, 1.0,
                     [(0, 800, 0.5), (24, 800, 0.5)], [(24.9, 110.0), (47.5, 18.0)], "Nessuna", False, None),
    'cipro_hirt': ('Ciprofloxacina', models.CIPRO_MODELLI[0], 8 * 365, 26.0, 128.0, 0.5, 0.25,
                   [(0, 260, 1.0), (8, 260, 1.0), (16, 260, 1.0)], [(17.5, 3.0), (23.5, 0.6)],
                   "Nessuna", False, None),
    'cipro_forrest_adulto': ('Ciprofloxacina', models.CIPRO_MODELLI[2], 55 * 365, 75.0, 172.0, 1.6, 0.5,
                             [(0, 400, 1.0), (12, 400, 1.0)], [(13.5, 4.5), (23.5, 1.4)], "Nessuna", False, None),
    'cipro_rajagopalan': ('Ciprofloxacina', models.CIPRO_MODELLI[1], 4 * 365, 16.0, 102.0, 0.3, 0.5,
                          [(0, 160, 1.0), (8, 160, 1.0)], [(9.5, 2.5)], "Nessuna", False, None),
    'cef_bambino_critico': ('Ceftriaxone', None, int(2.53 * 365.25), 14.0, 93.0, 0.40, 0.5,
                            [(0, 1400, 0.5), (24, 1400, 0.5), (48, 1400, 0.5)], [(49, 210.0), (71.5, 35.0)],
                            "Nessuna", False, None, False, 2.7),
    'cef_adolescente': ('Ceftriaxone', None, 15 * 365, 50.0, 165.0, 0.8, 1.0,
                        [(0, 2000, 0.5), (24, 2000, 0.5)], [(47.5, 28.0)], "Nessuna", False, None, False, 3.8),
    'cef_lattante': ('Ceftriaxone', None, 120, 5.5, 60.0, 0.25, 0.5,
                     [(0, 550, 0.5), (24, 550, 0.5)], [(47.5, 25.0)], "Nessuna", False, None, False, 3.0),
}
for i, m in enumerate(models.DALBA_MODELLI):
    CASI[f'dalba_{i}'] = ('Dalbavancina', m, 10 * 365, 30.0, 138.0, 0.45, 0.25,
                          [(0, 675, 0.5), (168, 675, 0.5)], [(168, 30.0), (336, 25.0)], "Nessuna", False, None)


# casi i cui livelli escono dal modello oltre 3 deviazioni standard (omega stretti di Lim, CRRT a flusso fisso)
FUORI_MODELLO = {'tobra_crrt', 'dapto_HD_adolescente'}


@pytest.mark.parametrize("nome", list(CASI))
def test_bayes_percorso_completo(nome):
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(str(RADICE), *CASI[nome]), default_timeout=120)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    assert bool(at.error) == (nome in FUORI_MODELLO), [e.value for e in at.error]
    assert all("incompatibili con il modello" in e.value for e in at.error)
    _sblocca(at)
    R = at.session_state['b_risultati']
    par = R['par']
    assert all(v > 0 for v in par.values() if v)
    # il MAP non deve restare incollato ai limiti (0,05–10 × prior)
    for k in ('CL', 'V1'):
        r = par[k] / R['prior']['par'][k]
        assert 0.06 < r < 9.5, (k, r)
    # le previsioni individuali devono avvicinarsi ai livelli più del prior
    storia, liv = R['storia'], R['livelli']
    t = [l['ore'] for l in liv]
    y = [l['conc'] for l in liv]
    import numpy as np
    err_ind = np.abs(np.log(pk.conc(par, storia, t, R['prior']['t_inf'])) - np.log(y)).sum()
    err_pop = np.abs(np.log(pk.conc(R['prior']['par'], storia, t, R['prior']['t_inf'])) - np.log(y)).sum()
    assert err_ind <= err_pop + 1e-6
    referto = [c.value for c in at.code if 'Proposta' in c.value or 'Forecast' in c.value]
    assert referto, "testo del referto mancante"
    assert "None" not in referto[-1] and "nan" not in referto[-1]
    btn = [b for b in at.button if b.label.startswith("Registra")]
    assert btn
    btn[0].click()
    at.run()
    assert not at.exception
    assert len(at.session_state['storico_bayes']['monitoraggi']) == 1


def test_regime_aminoglicoside_proposto_rispetta_i_criteri():
    """La riga scelta nella tabella deve davvero avere picco nel range e valle sotto soglia."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(str(RADICE), *CASI['amika_10h']), default_timeout=120)
    at.run()
    _sblocca(at)
    tab = [d.value for d in at.dataframe if 'Picco/MIC' in d.value.columns][0]
    scelte = tab[tab['OK'] == 'sì']
    assert len(scelte), tab
    r = scelte.iloc[0]
    assert r['Valle'] < models.AMINO_SOGLIE['Amikacina']['valle']
    assert r['Picco'] >= 0.95 * max(10 * 4.0, 20)


def _harness_render(radice):
    import sys
    sys.path.insert(0, radice)
    import streamlit as st
    from pigato_bayes import bayes_page as bp
    st.session_state.setdefault('b_farmaco', 'Gentamicina')
    bp.render()


def test_pagina_bayes_si_apre_e_chiede_i_dati():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness_render, args=(str(RADICE),), default_timeout=60)
    at.run()
    assert not at.exception
    assert any("sesso" in w.value for w in at.warning)          # gate: codice e sesso
    at.text_input(key='b_codice').input("T1")
    at.selectbox(key='b_sesso').set_value("Femmina")
    at.run()
    assert not at.exception
    assert any("Campi da compilare" in w.value for w in at.warning)
    [b for b in at.button if b.label.startswith("Avvia")][0].click()
    at.run()
    assert not at.exception and any("Compila prima" in e.value for e in at.error)


@pytest.mark.parametrize("nome", ['dapto_bambino', 'dapto_HD_adolescente', 'cipro_hirt', 'genta_10h_bambino'])
def test_auc_a_regime_uguale_dose_su_cl(nome):
    """A regime AUC24 = dose × (24/τ) / CL, qualunque sia l'accumulo."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(str(RADICE), *CASI[nome]), default_timeout=120)
    at.run()
    R = at.session_state['b_risultati']
    tau = R['tau_med'] or 24
    assert R['auc24_ss'] == pytest.approx(R['storia'][-1]['dose'] * 24 / tau / R['par']['CL'], rel=0.01)
    assert R['auc24_ss'] >= R['auc24'] * 0.98


def test_livello_zero_mostra_errore():
    """Un livello di 0 mg/L (es. sotto il limite di quantificazione) non deve produrre una stima."""
    from streamlit.testing.v1 import AppTest
    caso = list(CASI['dapto_bambino'])
    caso[8] = [(73, 95.0), (95.5, 0.0)]
    at = AppTest.from_function(_harness, args=(str(RADICE), *caso), default_timeout=120)
    at.run()
    assert not at.exception
    assert any("maggiori di zero" in e.value for e in at.error)
    assert at.session_state['b_risultati'] is None if 'b_risultati' in at.session_state else True


def test_avviso_parametro_al_limite_a_video_e_nel_referto():
    """Livello incompatibile col modello (picco 1 mg/L contro ~60): avviso in pagina e nel referto."""
    from streamlit.testing.v1 import AppTest
    caso = list(CASI['dapto_bambino'])
    caso[8] = [(73, 1.0)]
    at = AppTest.from_function(_harness, args=(str(RADICE), *caso), default_timeout=120)
    at.run()
    assert not at.exception
    assert any("limite superiore" in e.value for e in at.error)
    _sblocca(at)
    referto = [c.value for c in at.code if 'Proposta' in c.value or 'Forecast' in c.value]
    assert referto and "ATTENZIONE" in referto[-1]


def _sblocca(at):
    """Spunta gli avvisi: senza la spunta proposta e referto non si vedono."""
    caselle = [c for c in at.checkbox if c.label.startswith("Ho letto l'avviso")]
    if not caselle:
        return at, False
    for c in caselle:
        c.check()
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    return at, True


def _esegui(caso, spunta=True):
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(str(RADICE), *caso), default_timeout=120)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    if spunta:
        _sblocca(at)
    return at, [c.value for c in at.code if 'Proposta' in c.value or 'Forecast' in c.value][-1]


def _dapto(livelli):
    """10 anni, 30 kg, quattro dosi da 280 mg in infusione breve; attesi circa 80 mg/L dopo la dose delle 72 h."""
    return ('Daptomicina', None, 10 * 365, 30.0, 138.0, 0.4, 0.5,
            [(0, 280, 0.08), (24, 280, 0.08), (48, 280, 0.08), (72, 280, 0.08)], livelli, "Nessuna", False, None)


def test_picco_incompatibile_avvisa_e_chiede_la_spunta():
    """Un picco dieci volte più basso dell'atteso gonfia il volume: la proposta si vede solo dopo la spunta."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(str(RADICE), *_dapto([(71.9, 1.2), (72.5, 5.8)])),
                               default_timeout=120)
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    assert not [c for c in at.code if 'Proposta' in c.value], "il referto non deve comparire prima della spunta"
    assert any("fuori dalla popolazione" in w.value for w in at.warning)
    at, spuntato = _sblocca(at)
    assert spuntato
    referto = [c.value for c in at.code if 'Proposta' in c.value][-1]
    assert "Livelli incompatibili con il modello" in referto and "volume centrale" in referto
    assert "Escludendo il livello di 5,8 mg/L" in referto          # indica il campione da controllare
    assert at.session_state['b_risultati']['par']['V1'] > 5 * at.session_state['b_risultati']['prior']['par']['V1']


@pytest.mark.parametrize("livelli", [[(71.9, 1.2)], [(71.9, 1.2), (72.5, 58.0)]])
def test_livelli_compatibili_non_danno_avvisi(livelli):
    at, referto = _esegui(_dapto(livelli))
    assert not at.error and "ATTENZIONE" not in referto and "MANTIENI" in referto


def test_riduzione_resta_anche_con_livelli_incompatibili():
    """Un livello molto alto può essere un accumulo vero: la riduzione si propone, dopo la spunta."""
    caso = list(CASI['amika_10h'])
    caso[8] = [(10, 35.0)]
    at, referto = _esegui(caso)
    assert "incompatibili" in referto and "Proposta: 330 mg" in referto


@pytest.mark.parametrize("nome,livelli", [
    ('cipro_rajagopalan', [(9.5, 0.25)]),                       # residuo oltre soglia, parametri nella norma
    ('dapto_HD_adolescente', [(47.5, 2.5)]),
])
def test_livelli_incompatibili_bloccano_finche_non_si_spunta(nome, livelli):
    """La proposta resta, anche se è un aumento, ma solo dopo la spunta dell'avviso."""
    from streamlit.testing.v1 import AppTest
    caso = list(CASI[nome])
    caso[8] = livelli
    at = AppTest.from_function(_harness, args=(str(RADICE), *caso), default_timeout=120)
    at.run()
    assert not [c for c in at.code if 'Proposta' in c.value]
    at, _ = _sblocca(at)
    referto = [c.value for c in at.code if 'Proposta' in c.value][-1]
    assert "Livelli incompatibili con il modello" in referto


def test_incompatibilita_parametri_e_residui():
    prior, om = {'CL': 1.0, 'V1': 10.0}, {'CL': 0.3, 'V1': 0.2}
    dosi = [{'ore': 0.0, 'dose': 100.0, 'tinf': 0.5}]
    c = float(pk.conc(prior, dosi, 5.0)[0])
    assert pk.incompatibilita(prior, om, prior, dosi, [{'ore': 5.0, 'conc': c}], 0.1) == ([], [])
    par = {'CL': 1.0, 'V1': 10.0 * 2.718281828 ** 0.62}         # 3,1 deviazioni standard
    parametri, _ = pk.incompatibilita(prior, om, par, dosi, [], 0.1)
    assert [x['nome'] for x in parametri] == ['V1'] and parametri[0]['z'] == pytest.approx(3.1, abs=0.01)
    _, residui = pk.incompatibilita(prior, om, prior, dosi, [{'ore': 5.0, 'conc': c * 1.35}], 0.1, errore='lineare')
    assert residui[0]['z'] == pytest.approx(3.5, abs=0.01)


def test_fuori_scheda_tecnica_avvisa_e_chiede_la_spunta():
    """Ciprofloxacina a 10 mg/kg ogni 8 h: il target chiede di più della dose delle schede."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(str(RADICE), *CASI['cipro_rajagopalan']), default_timeout=120)
    at.run()
    assert not [c for c in at.code if 'Proposta' in c.value]
    assert any("Fuori scheda tecnica" in w.value for w in at.warning)
    at, _ = _sblocca(at)
    referto = [c.value for c in at.code if 'Proposta' in c.value][-1]
    assert "Tetto di dose: 160 mg per somministrazione (10 mg/kg)" in referto
    assert "Fuori scheda tecnica" in referto and "276 mg" in referto
    assert "Proposta: AUMENTA: 276 mg" in referto           # la dose calcolata resta


@pytest.mark.parametrize("nome,atteso", [
    ('amika_10h', "Tetto di dose: 750 mg per somministrazione (30 mg/kg)"),
    ('genta_10h_bambino', "Tetto di dose: 142 mg per somministrazione (7,5 mg/kg)"),
    ('dapto_bambino', "Tetto di dose: 360 mg per somministrazione (12 mg/kg)"),
    ('dapto_adulto', "Tetto di dose: 960 mg per somministrazione (12 mg/kg)"),
    ('dalba_0', "Tetto di dose: 540 mg per somministrazione (18 mg/kg)"),
])
def test_il_referto_dichiara_sempre_il_tetto(nome, atteso):
    _, referto = _esegui(CASI[nome])
    assert atteso in referto


def test_fibrosi_cistica_alza_il_tetto_degli_aminoglicosidi():
    """Amikacina: 30 mg/kg di norma, 40 in fibrosi cistica."""
    caso = list(CASI['amika_10h'])
    _, senza = _esegui(caso)
    _, con = _esegui(caso + [True])
    assert "750 mg per somministrazione (30 mg/kg)" in senza
    assert "1000 mg per somministrazione (40 mg/kg)" in con and "fibrosi cistica" in con


def test_tobramicina_fibrosi_dal_modello_di_hennig():
    """Scegliere Hennig 2008 vale come dichiarare la fibrosi cistica: 10 mg/kg, max 600 mg."""
    _, referto = _esegui(CASI['tobra_fc'])
    assert "Tetto di dose: 380 mg per somministrazione (10 mg/kg)" in referto and "fibrosi cistica" in referto


def test_tobramicina_in_fibrosi_cistica_riporta_l_auc24():
    import re
    nota = "intervallo proposto in fibrosi cistica 80–120 mg·h/L, da confermare (Harwood 2026)"
    _, hennig = _esegui(CASI['tobra_fc'])
    assert nota in hennig
    caso = list(CASI['tobra_fc'])
    caso[1] = models.AMINO_MODELLI['Tobramicina'][0]          # modello non specifico della FC
    at, senza = _esegui(caso)
    _, con = _esegui(caso + [True])
    assert nota not in senza and nota in con
    R_ = at.session_state['b_risultati']
    auc = float(re.search(r"AUC24 a regime ([\d.,]+) mg", con)[1].replace('.', '').replace(',', '.'))
    assert auc == pytest.approx(380 / R_['par']['CL'], rel=0.03)          # dose ogni 24 h su CL
    _, amika = _esegui(list(CASI['amika_10h']) + [True])
    assert nota not in amika


def test_tobramicina_in_fibrosi_cistica_ha_picco_20_40():
    """Picco 27 mg/L e AUC24 109 mg·h/L sono in target: la dose di 10 mg/kg resta."""
    at, fc = _esegui(CASI['tobra_fc'])
    assert "Proposta: 380 mg (10 mg/kg) ogni 24 h" in fc
    assert [at.number_input(key=f'b_am_{k}_fc').value for k in ('plo', 'phi')] == [20.0, 40.0]
    caso = list(CASI['tobra_fc'])
    caso[1] = models.AMINO_MODELLI['Tobramicina'][0]
    at, _ = _esegui(caso)
    assert [at.number_input(key=f'b_am_{k}').value for k in ('plo', 'phi')] == [15, 20]


def test_tetto_per_eta_e_intervallo():
    """Il tetto segue l'età; i limiti per 24 h si riportano all'intervallo in uso."""
    assert models.tetto_dose('Daptomicina', 30, 3.5)[0] == pytest.approx(42.0)          # 12 mg/kg sotto i 2 mesi
    assert models.tetto_dose('Daptomicina', 200, 7.0)[0] == pytest.approx(98.0)         # 14 mg/kg
    assert models.tetto_dose('Daptomicina', 15 * 365, 50.0)[0] == pytest.approx(600.0)  # 12 mg/kg dai 12 anni
    assert models.tetto_dose('Ciprofloxacina', 8 * 365, 60.0, 8.0)[0] == pytest.approx(400.0)   # tetto assoluto
    assert models.tetto_dose('Ciprofloxacina', 40 * 365, 70.0, 24.0)[0] == pytest.approx(400.0)
    assert models.tetto_dose('Amikacina', 8 * 365, 80.0, 24.0)[0] == pytest.approx(1500.0)      # 1,5 g al giorno
    assert models.tetto_dose('Vancomicina', 8 * 365, 25.0)[0] == pytest.approx(2000.0)   # 80 mg/kg/die
    assert models.tetto_dose('Metronidazolo', 8 * 365, 25.0) == (None, "")


def test_tetto_del_ceftriaxone():
    """Ceftriaxone: 50 mg/kg nel neonato, 100 mg/kg nel bambino con il limite di 4 g al giorno."""
    assert models.tetto_dose('Ceftriaxone', 10, 3.2, 24.0)[0] == pytest.approx(160.0)
    assert models.tetto_dose('Ceftriaxone', 8 * 365, 25.0, 24.0)[0] == pytest.approx(2500.0)
    # 100 mg/kg su 50 kg sarebbero 5 g: vince il limite assoluto
    assert models.tetto_dose('Ceftriaxone', 15 * 365, 50.0, 24.0)[0] == pytest.approx(4000.0)
    # a q12h il limite per 24 h si divide fra le due somministrazioni
    assert models.tetto_dose('Ceftriaxone', 8 * 365, 25.0, 12.0)[0] == pytest.approx(1250.0)
    assert models.tetto_dose('ceftriaxone', 8 * 365, 25.0, 24.0)[0] == pytest.approx(2500.0)


def test_eta_gestazionale_arriva_al_prior_della_daptomicina():
    """
    _prior passava eg_sett solo a prior_amino: per un neonato pretermine in daptomicina l'EG
    veniva ignorata e l'eGFR atteso per l'età calcolato su 40 settimane, quindi la clearance
    stimata era ridotta più del dovuto (0,018 invece di 0,023 L/h a 10 giorni, EG 28, 1,1 kg).
    """
    from pigato_bayes import bayes_page as bp, renal
    gg, peso, altezza, crea, sesso = 10, 1.1, 37.0, 0.9, 'Maschio'

    def cl(eg_sett):
        eg = renal.egfr_scelta(gg / 365.25, sesso, peso, altezza, crea, eg_sett)
        pr = bp._prior('Daptomicina', sesso, gg, peso, altezza, crea, eg_sett, eg,
                       False, 0.85, 2.0, 'Nessuna', None)
        return pr['par']['CL']

    con_eg, senza_eg = cl(28.0), cl(None)
    assert con_eg > senza_eg * 1.2          # l'EG vale più del 20% di clearance
    assert con_eg == pytest.approx(0.0230, abs=0.0005)
    assert senza_eg == pytest.approx(0.0179, abs=0.0005)
    # il prior della daptomicina accetta e usa davvero eg_sett
    diretto = models.prior_dapto(sesso, gg, peso, crea, False, 0.85, 2.0, 'Nessuna',
                                 altezza=altezza, eg_sett=28.0)['par']['CL']
    assert diretto == pytest.approx(con_eg, rel=1e-9)


def test_albumina_salvata_e_ripristinata_nello_storico():
    """
    L'albumina del ceftriaxone decide la frazione libera: se non entra nel record e non torna
    nel widget, riaprire un paziente dallo storico cambia la valutazione senza dirlo.
    """
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(str(RADICE), *CASI['cef_bambino_critico']),
                               default_timeout=120)
    at.run()
    _sblocca(at)
    [b for b in at.button if b.label.startswith("Registra")][0].click()
    at.run()
    rec = at.session_state['storico_bayes']['monitoraggi'][-1]
    assert rec['albumina'] == 2.7

    # e il record si ricarica nei widget
    def _ricarica(radice, dati):
        import sys
        sys.path.insert(0, radice)
        from pigato_bayes import bayes_page as bp
        bp._widget_da_json(dati)

    import streamlit as st
    at2 = AppTest.from_function(_ricarica, args=(str(RADICE), {'codice_paziente': 'TEST',
                                                               'sesso': 'Maschio',
                                                               'monitoraggi': [rec]}),
                                default_timeout=60)
    at2.run()
    assert not at2.exception, [e.value for e in at2.exception]
    assert at2.session_state['b_alb'] == 2.7


def test_valle_della_ciprofloxacina_ha_una_sola_soglia():
    """
    A esattamente 2,00 mg/L la card e l'allerta segnavano rosso ('Cmin ≥ 2') ma la proposta
    restava MANTIENI, perché usava 'cmin > 2'. Ora card, allerta e proposta leggono la stessa
    variabile, ricavata da una sola soglia. Il caso è di confine — cmin a regime è calcolato,
    non misurato — ma la doppia soglia poteva allontanarsi a ogni modifica.
    """
    import inspect
    from pigato_bayes import bayes_page as bp
    assert bp.CIPRO_CMIN_TOX == 2.0
    fonte = inspect.getsource(bp._pannello_cipro)
    # un solo confronto sulla valle, e nessun 2 scritto a mano accanto a cmin
    assert fonte.count("cmin >= CIPRO_CMIN_TOX") == 1
    assert "cmin > 2" not in fonte and "cmin >= 2" not in fonte
    # anche i testi leggono la costante: la soglia stampata non può allontanarsi da quella usata
    assert "< 2)" not in fonte and "≥ 2 mg/L" not in fonte
    assert fonte.count("valle_alta =") == 1


# ------------------------------------------------------------------
# Grafico del profilo

def _curve(at):
    import json
    spec = json.loads(at.get('plotly_chart')[0].proto.spec)
    return spec['layout'], {t['name'].split(':')[0]: t for t in spec['data']}


def _avvia(nome):
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(str(RADICE), *CASI[nome]), default_timeout=120)
    return at.run()


def test_grafico_nasconde_la_proposta_finche_l_avviso_non_e_spuntato():
    at = _avvia('tobra_crrt')
    assert [c for c in at.checkbox if c.label.startswith("Ho letto l'avviso")]
    assert 'Proposta' not in _curve(at)[1]
    assert at.toggle(key='b_gr_proposta').disabled


@pytest.mark.parametrize("nome", ['dapto_bambino', 'cipro_hirt', 'cef_bambino_critico', 'tobra_fc'])
def test_grafico_comandi(nome):
    at = _avvia(nome)
    _sblocca(at)
    referto = at.code[0].value
    layout, curve = _curve(at)
    assert {'Popolazione', 'Paziente (MAP)', 'Proposta', 'Livelli misurati'} <= set(curve)
    assert layout['hovermode'] == 'x unified' and layout['yaxis'].get('type') != 'log'
    # la dose in legenda è quella della proposta nel referto
    import re
    mg = re.search(r'Proposta: ([\d,]+) mg', curve['Proposta']['name']).group(1)
    assert re.search(rf'Proposta: .*?\b{mg} mg', referto), (mg, referto)
    assert any('Valle' in a['text'] for a in layout['annotations'])
    at.toggle(key='b_gr_log').set_value(True)
    at.toggle(key='b_gr_soglie').set_value(False)
    at.toggle(key='b_gr_proposta').set_value(False)
    at.run()
    assert not at.exception
    layout, curve = _curve(at)
    assert layout['yaxis']['type'] == 'log' and 'Proposta' not in curve
    assert not any('Valle' in a['text'] for a in layout.get('annotations', []))
    assert at.code[0].value == referto        # i comandi non toccano il referto


def test_curva_proposta_e_quella_del_motore():
    """Prosegue le dosi date con il regime proposto; la MAP prosegue con quello in atto."""
    import numpy as np
    from pigato_bayes import charts
    par, pop = {'CL': 1.0, 'V1': 10.0}, {'CL': 1.5, 'V1': 12.0}
    storia = [{'ore': 0.0, 'dose': 300.0, 'tinf': 0.5}, {'ore': 24.0, 'dose': 300.0, 'tinf': 0.5}]
    for log in (False, True):
        fig = charts.profilo('X', storia, [{'ore': 47.0, 'conc': 3.0}], par, pop, 0.5, log=log, tau_att=24.0,
                             proposta={'dose': 200.0, 'tau': 12.0, 'inizio': 36.0, 'testo': '200 mg ogni 12 h'})
        c = {t.name: t for t in fig.data}
        x, y = np.array(c['Proposta: 200 mg ogni 12 h'].x), np.array(c['Proposta: 200 mg ogni 12 h'].y, float)
        # il regime nuovo non può cominciare prima dell'ultimo livello misurato
        nuove = [{'ore': 47.0 + 12 * i, 'dose': 200.0, 'tinf': 0.5} for i in range(5)]
        ok = ~np.isnan(y)
        assert ok.sum() > 100
        assert np.allclose(y[ok], pk.conc(par, storia + nuove, x[ok], 0.5))
        x, y = np.array(c['Paziente (MAP)'].x), np.array(c['Paziente (MAP)'].y, float)
        ok = ~np.isnan(y)
        assert x[-1] >= 47 + 48
        attuali = [{'ore': 48.0 + 24 * i, 'dose': 300.0, 'tinf': 0.5} for i in range(3)]
        assert np.allclose(y[ok], pk.conc(par, storia + attuali, x[ok], 0.5))


def _harness_scelta(radice):
    import sys
    sys.path.insert(0, radice)
    from pigato_bayes import bayes_page as bp
    bp.render()


def test_ogni_farmaco_si_sceglie_dalla_pagina_iniziale():
    """Ogni molecola di FARMACI ha il suo pulsante, e il pulsante apre quella molecola."""
    from streamlit.testing.v1 import AppTest
    from pigato_bayes import bayes_page as bp
    at = AppTest.from_function(_harness_scelta, args=(str(RADICE),), default_timeout=60).run()
    assert not at.exception
    assert [b.key for b in at.button if (b.key or '').startswith('b_sel_')] == [f'b_sel_{f}' for f in bp.FARMACI]
    for f in bp.FARMACI:
        at = AppTest.from_function(_harness_scelta, args=(str(RADICE),), default_timeout=60).run()
        at.button(key=f'b_sel_{f}').click().run()
        assert not at.exception, f
        assert at.session_state['b_farmaco'] == f


def test_auc24_del_prior_calcolata_come_quella_del_paziente():
    """La colonna Prior della tabella usa lo stesso calcolo della colonna MAP."""
    from pigato_bayes import bayes_page as bp
    for nome in ('dapto_bambino', 'cipro_hirt', 'cef_bambino_critico', 'tobra_fc', 'dalba_0'):
        R = _avvia(nome).session_state['b_risultati']
        assert bp._auc24_regime(R['par'], R) == pytest.approx(R['auc24_ss'], rel=1e-9), nome


def test_scheda_mostra_attuale_e_proposto():
    at = _avvia('tobra_12a')
    scheda = [m.value for m in at.markdown if 'class="pg-prop ' in m.value][0]
    assert scheda.count('class="pg-att"') == 3 and "Tetto" in scheda
    # con un avviso da spuntare si vedono i valori a regime, non la proposta
    at = _avvia('dapto_HD_adolescente')
    assert not [m for m in at.markdown if 'class="pg-prop ' in m.value]
    assert [m for m in at.markdown if "Cmin a regime" in m.value] and not at.code

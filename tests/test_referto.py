"""
Referto di consulenza: logica di decisione e percorso completo (AppTest) sui 32 farmaci.
Eseguire con:  python -m pytest tests -q
"""

import json
import sys
from pathlib import Path

import pytest

RADICE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(RADICE))

from pigato_bayes import referto_page as rp, rules  # noqa: E402

R = rules.REGOLE


def val(fid, lv, mic=None, kp=None, sede='sistemico', gruppo='—', eta=None):
    return rp._valuta(R[fid]['tipo'], R[fid], lv, mic, kp, sede, 1000, None, gruppo, fid, eta)


# ------------------------------------------------------------------ decisioni
def test_css_decide_sul_rapporto_piu_basso():
    # piperacillina Css 40, MIC 8 → plasma ×5 (MANTIENI); polmone Kp 0,4 → sito ×2 → AUMENTA +25
    v = val('piperacillin-tazobactam', {'conc': 40.0}, mic=8, kp=0.4, sede='lung')
    assert v['r_plasma'] == pytest.approx(5) and v['r_sito'] == pytest.approx(2)
    assert (v['azione'], v['pct'], v['base']) == ('AUMENTA', 25, 'sito')


def test_css_tossicita_forza_riduzione():
    v = val('meropenem', {'conc': 70.0}, mic=8)            # ×8,75 → RIDUCI −25 e tox > 64,2
    assert v['azione'] == 'RIDUCI' and v['tox']
    v = val('meropenem', {'conc': 70.0}, mic=16)           # ×4,4 → MANTIENI, ma tox → RIDUCI
    assert (v['azione'], v['pct']) == ('RIDUCI', -25)


def test_range_linezolid_e_teicoplanina():
    assert val('linezolid', {'conc': 9.5})['azione'] == 'RIDUCI'
    assert val('linezolid', {'conc': 1.5})['pct'] == 25
    assert val('teicoplanin', {'conc': 35})['azione'] == 'SOSPENDI'


def test_dalbavancina_sotto_target():
    assert val('dalbavancin', {'conc': 6.0})['azione'] == 'DOSE AGGIUNTIVA'
    assert val('dalbavancin', {'conc': 12.0})['azione'] == 'DOSE AGGIUNTIVA'
    assert val('dalbavancin', {'conc': 18.0})['azione'] == 'MANTIENI'


def test_dalbavancina_stessa_soglia_del_forecast():
    from pigato_bayes import models
    predefinita = next(iter(models.DALBA_MIC_OPZIONI.values()))      # prima voce del menu del forecast
    soglia = models.dalba_soglia_auc(models.DALBA_TARGET_FAUC_MIC, predefinita, models.DALBA_FU)
    assert predefinita == 0.25
    assert R['dalbavancin']['target'][0] == pytest.approx(soglia, abs=0.005)
    assert val('dalbavancin', {'conc': 16.0}, mic=0.06)['azione'] == 'DOSE AGGIUNTIVA'


def test_vancomicina_auc():
    v = val('vancomycin', {'auc': 300.0, 'conc': None}, mic=1)
    assert v['azione'] == 'AUMENTA' and v['pct'] == round(500 / 300 * 100 - 100)
    v = val('vancomycin', {'auc': 800.0, 'conc': None}, mic=1)
    assert v['azione'] == 'RIDUCI'


def test_vancomicina_target_non_si_scala_con_la_mic():
    """Rybak 2020 racc. 5 e Matsumoto 2022: target AUC24 400-600 qualunque sia la MIC."""
    for mic in (0.25, 0.5, 1, 2):
        v = val('vancomycin', {'auc': 500.0, 'conc': None}, mic=mic)
        assert (v['azione'], v['pct']) == ('MANTIENI', 0), mic
        assert not v['tox'], mic
    assert val('vancomycin', {'auc': 350.0, 'conc': None}, mic=2)['azione'] == 'AUMENTA'
    # con MIC diversa da 1 il referto dichiara perché il target non cambia
    assert any('non si riduce' in x for x in val('vancomycin', {'auc': 500.0, 'conc': None}, mic=0.5)['righe'])


def test_vancomicina_valle_pediatrica():
    """Rybak 2020, racc. 21: sotto i 18 anni la soglia di valle è 15 mg/L."""
    lv = {'mod': 'Due livelli (picco e valle)', 'auc': 550.0, 'cmin_est': 17.0}
    assert not val('vancomycin', lv, mic=1)['tox']
    v = val('vancomycin', lv, mic=1, eta=8.0)
    assert v['tox'] and '15' in v['tox'] and v['azione'] == 'RIDUCI'
    assert '15' in rules.soglia_tox(R['vancomycin'], False, pediatrico=True)[0]
    assert '20' in rules.soglia_tox(R['vancomycin'], False)[0]


def test_daptomicina_939_e_una_auc_non_un_rapporto():
    """Garreau 2023 (Clin Infect Dis 77:1372-1380): target AUC24 666-939 mg·h/L."""
    two = 'Due livelli (picco e valle)'
    for mic in (0.125, 0.25, 0.5, 1):
        v = val('daptomycin', {'auc': 800.0, 'cmin_est': 12.0, 'mod': two}, mic=mic)
        assert (v['azione'], v['pct']) == ('MANTIENI', 0), mic
    v = val('daptomycin', {'auc': 500.0, 'cmin_est': 8.0, 'mod': two}, mic=0.25)
    assert v['azione'] == 'AUMENTA'
    # MIC alta: il rapporto 666 richiederebbe un'AUC oltre la soglia di tossicità
    v = val('daptomycin', {'auc': 800.0, 'cmin_est': 12.0, 'mod': two}, mic=2)
    assert v['azione'] == 'AUMENTA' and any('soglia di tossicità' in x for x in v['righe'])
    assert val('daptomycin', {'auc': 1000.0, 'cmin_est': 12.0, 'mod': two}, mic=0.25)['azione'] == 'RIDUCI'


def test_nuovi_beta_lattamici_rapporto_sulla_frazione_libera():
    """Gatti 2025 (Ther Drug Monit 47:809-819, tab. 1): fCss/MIC 4-8."""
    # cefiderocol legato al 58%: Css 40 con MIC 2 dà fCss/MIC 8,4 (totale 20, fuori fascia)
    v = val('cefiderocol', {'conc': 40.0, 'tipo_livello': 'Css'}, mic=2)
    assert v['r_plasma'] == pytest.approx(8.4) and v['azione'] == 'RIDUCI' and v['pct'] == -25
    assert val('cefiderocol', {'conc': 20.0, 'tipo_livello': 'Css'}, mic=2)['azione'] == 'MANTIENI'
    # i beta-lattamici tradizionali restano sulla concentrazione totale (Gatti 2022, tab. 1)
    assert val('meropenem', {'conc': 40.0, 'tipo_livello': 'Css'}, mic=8)['r_plasma'] == pytest.approx(5)
    assert val('piperacillin-tazobactam', {'conc': 40.0}, mic=8)['r_plasma'] == pytest.approx(5)
    # meropenem-vaborbactam ha il legame del 2% dichiarato nella fonte dei nuovi beta-lattamici
    assert val('meropenem-vaborbactam', {'conc': 40.0, 'tipo_livello': 'Css'}, mic=8)['r_plasma'] == pytest.approx(4.9)


def test_target_congiunto_del_ceftolozano():
    """Gatti 2025: target congiunto con il tazobactam solo negli Enterobacterales ESBL."""
    lv = {'conc': 30.0, 'tipo_livello': 'Css', 'comp': 2.0}
    v = val('ceftolozane-tazobactam', lv, mic=4, gruppo='enterobacterales')
    assert v['azione'] == 'AUMENTA' and v['pct'] == 25        # tazobactam fCss 1,54 < CT 4
    assert val('ceftolozane-tazobactam', lv, mic=4, gruppo='p_aeruginosa')['azione'] == 'MANTIENI'


def test_vancomicina_continua_css_non_e_una_valle():
    # Css 22 → AUC 528, MIC 1: in target; la Css non va confrontata con la soglia di valle 20
    lv = {'mod': 'Infusione continua (Css)', 'conc': 22.0, 'auc': 22.0 * 24}
    v = val('vancomycin', lv, mic=1)
    assert v['azione'] == 'MANTIENI' and not v['tox']


def test_vancomicina_intermittente_valle_alta():
    lv = {'mod': 'Due livelli (picco e valle)', 'auc': 550.0, 'cmin_est': 21.0, 'valle': 21.0}
    v = val('vancomycin', lv, mic=1)
    assert v['azione'] == 'RIDUCI' and v['tox']


def test_aminoglicosidi():
    assert val('gentamicin', {'picco': 6.0, 'valle': 0.3}, mic=1)['azione'] == 'AUMENTA'
    assert val('gentamicin', {'picco': 10.0, 'valle': 0.3}, mic=1)['azione'] == 'MANTIENI'
    assert val('gentamicin', {'picco': 14.0, 'valle': 0.3}, mic=1)['azione'] == 'RIDUCI'
    v = val('amikacin', {'picco': 40.0, 'valle': 6.0}, mic=4)
    assert v['azione'] == 'ALLUNGA INTERVALLO' and 'nefrotossicità' in v['tox']


def test_fluorochinoloni():
    assert val('ciprofloxacin', {'picco': 3.0}, mic=0.5)['azione'] == 'AUMENTA'
    assert val('ciprofloxacin', {'picco': 6.0, 'valle': 2.5}, mic=0.5)['azione'] == 'RIDUCI'
    assert val('levofloxacin', {'picco': 12.0, 'valle': 2.4}, mic=1)['azione'] == 'ALLUNGA INTERVALLO'


def test_fosfomicina_e_cotrimossazolo():
    v = val('fosfomycin', {'auc': 50 * 24}, mic=32, gruppo='enterobacterales')   # 37,5 < 83,3
    assert v['azione'] == 'AUMENTA' and v['pct'] == 50
    assert val('sulfamethoxazole-trimethoprim', {'tmp': 20.0, 'smx': 150.0})['azione'] == 'RIDUCI'
    assert val('sulfamethoxazole-trimethoprim', {'tmp': 3.0, 'smx': 80.0})['azione'] == 'AUMENTA'


def test_errori_senza_dati():
    assert 'errore' in val('meropenem', {'conc': None}, mic=2)
    assert 'errore' in val('vancomycin', {'conc': None})
    assert 'errore' in val('gentamicin', {})


def test_regime_default():
    assert rp._regime_default(3000, "Intermittente", 8, "mg", "AUMENTA") == "1000 mg ogni 8 h (3000 mg/die)"
    assert "ogni 36 h" in rp._regime_default(400, "Intermittente", 24, "mg", "ALLUNGA INTERVALLO")
    assert rp._regime_default(3000, "Intermittente", 8, "mg", "SOSPENDI") == ""


# ------------------------------------------------------------------ percorso completo
def _harness(fid, livelli, radice):
    import sys
    sys.path.insert(0, radice)
    import streamlit as st
    from pigato_bayes import referto_page as rp
    rp._tabella_livelli = lambda chiave, etichetta, n_righe=1: [{'data': d, 'conc': c} for d, c in livelli]
    st.session_state.setdefault('r_farmaco', fid)
    rp.render()


AGENTI = [a['id'] for a in json.loads((RADICE / 'pigato_bayes/data/tdm_targets.json').read_text())['agents']]


def _sblocca(at):
    """Spunta gli avvisi: finché non sono spuntati, valutazione e referto non si vedono. Un avviso
    può comparire dopo che il precedente è stato spuntato, quindi si ripete finché ne restano."""
    trovate = False
    for _ in range(5):
        caselle = [c for c in at.checkbox if c.label.startswith("Ho letto l'avviso") and not c.value]
        if not caselle:
            break
        for c in caselle:
            c.check()
        at.run()
        trovate = True
    return trovate


def _imposta(at, etichetta, valore):
    for w in at.number_input:
        if w.label == etichetta:
            w.set_value(valore)
            at.run()
            return True
    return False


def _input_per_tipo(tipo):
    return {
        'css': {},
        'range': {},
        'info': {},
        'auc': {"Picco (mg/L)": 30.0, "Valle (mg/L)": 10.0},
        'fauc': {"Css (mg/L)": 60.0},
        'amino': {"Picco 30 min dopo fine infusione (mg/L)": 9.0, "Valle prima della dose (mg/L)": 0.4},
        'fq': {"Picco (mg/L)": 4.0, "Valle (mg/L)": 0.6},
        'smx': {"Trimetoprim, picco (mg/L)": 7.0, "Sulfametossazolo, picco (mg/L)": 150.0},
    }[tipo]


@pytest.mark.parametrize("fid", AGENTI)
@pytest.mark.parametrize("paziente", [
    {"Età (anni)": 8.0, "Peso (kg)": 26.0, "Altezza (cm)": 128.0, "Creatinina (mg/dL)": 0.4},
    {"Età (anni)": 62.0, "Peso (kg)": 78.0, "Altezza (cm)": 174.0, "Creatinina (mg/dL)": 2.4},
], ids=["bambino", "adulto_IR"])
def test_referto_tutti_i_farmaci(fid, paziente):
    from streamlit.testing.v1 import AppTest
    tipo = R.get(fid, {'tipo': 'info'})['tipo']
    livelli = ([('20/11/2026', 40.0), ('23/11/2026', 30.0)] if tipo == 'css' else
               [('20/11/2026', 12.0), ('23/11/2026', 10.0)] if tipo in ('range', 'info') else [])
    at = AppTest.from_function(_harness, args=(fid, livelli, str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST01")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in paziente.items():
        assert _imposta(at, k, v), k
    if tipo not in ('css', 'fauc'):
        dose = "Dose per somministrazione (MUI)" if fid == 'colistin' else "Dose per somministrazione (mg)"
        assert _imposta(at, dose, 3.0 if fid == 'colistin' else 400.0)
    else:
        assert _imposta(at, "Dose giornaliera (mg/die)", 6000.0)
    for k, v in _input_per_tipo(tipo).items():
        assert _imposta(at, k, v), (k, [w.label for w in at.number_input])
    gruppi = [s for s in at.selectbox if s.label == "Gruppo di patogeni"][0]
    if len(gruppi.options) > 1:
        gruppi.set_value(gruppi.options[1])
        at.run()
        [r for r in at.radio if r.label == "Terapia"][0].set_value("Empirica (breakpoint EUCAST)")
        at.run()
    if fid == 'ceftriaxone':                    # albumina obbligatoria
        assert _imposta(at, "Albumina (g/dL)", 4.5)
    if not [w for w in at.number_input if w.label == "MIC (mg/L)"][0].value:
        _imposta(at, "MIC (mg/L)", 1.0)
    [s for s in at.selectbox if s.label == "Sede"][0].set_value("lung")
    at.run()
    _sblocca(at)
    assert not at.exception, [e.value for e in at.exception]
    referti = [c.value for c in at.code]
    assert referti, f"nessun referto per {fid}: {[i.value for i in at.info]}"
    testo = referti[0]
    assert "Commento:" in testo and "Ricontrolla dosaggio" in testo
    assert "- Soglia di tossicità:" in testo, fid
    if tipo == "css":
        assert "Bibliografia:" in testo and "doi:10.1186/s13054-022-04050-9" in testo
    import re
    assert not re.search(r"\bNone\b|\bnan\b", testo)
    # registrazione nello storico e JSON
    [b for b in at.button if b.label.startswith("Registra")][0].click()
    at.run()
    assert not at.exception
    sto = at.session_state['storico_referto']
    assert len(sto['monitoraggi']) == 1 and sto['monitoraggi'][0]['id_farmaco'] == fid
    json.dumps(sto, default=str)


def test_cambio_azione_aggiorna_la_dose():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('linezolid', [('23/11/2026', 1.5)], str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST02")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in {"Età (anni)": 40.0, "Peso (kg)": 70.0, "Altezza (cm)": 175.0, "Creatinina (mg/dL)": 0.9,
                 "Dose per somministrazione (mg)": 600.0, "Intervallo (h)": 12.0}.items():
        _imposta(at, k, v)
    nd = [w for w in at.number_input if w.label.startswith("Nuova dose")][0]
    assert nd.value == 1500.0           # 1200 mg/die +25%, oltre il tetto delle schede ma proposta
    az = [s for s in at.selectbox if s.label.startswith("Azione")][0]
    az.set_value("MANTIENI")
    at.run()
    nd = [w for w in at.number_input if w.label.startswith("Nuova dose")][0]
    assert nd.value == 1200.0


# ------------------------------------------------------------------ storico JSON
def _harness_ricarica(radice, payload):
    import io
    import sys
    sys.path.insert(0, radice)
    import streamlit as st
    from pigato_bayes import referto_page as rp, storage
    if 'caricato' not in st.session_state:
        st.session_state['caricato'] = True
        ok, msg, dati = storage.carica('referto', 'Linezolid', io.BytesIO(payload))
        st.session_state['esito'] = (ok, msg)
        if ok:
            rp._widget_da_json(dati)
        st.session_state['r_farmaco'] = 'linezolid'
    rp.render()


def test_json_andata_e_ritorno():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('linezolid', [('23/11/2026', 9.5)], str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("PZ-JSON")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in {"Età (anni)": 6.0, "Peso (kg)": 21.0, "Altezza (cm)": 116.0, "Creatinina (mg/dL)": 0.35,
                 "Dose per somministrazione (mg)": 210.0}.items():
        _imposta(at, k, v)
    [s for s in at.selectbox if s.label == "Depurazione extrarenale"][0].set_value("CRRT")
    at.run()
    [b for b in at.button if b.label.startswith("Registra")][0].click()
    at.run()
    from pigato_bayes import storage
    payload = storage.json_bytes(at.session_state['storico_referto'])

    at2 = AppTest.from_function(_harness_ricarica, args=(str(RADICE), payload), default_timeout=60)
    at2.run()
    assert at2.session_state['esito'][0], at2.session_state['esito']
    assert not at2.exception
    valori = {w.label: w.value for w in at2.number_input}
    assert valori["Peso (kg)"] == 21.0 and valori["Creatinina (mg/dL)"] == 0.35
    assert valori["Età (anni)"] == pytest.approx(6.0, abs=0.01)
    assert [s for s in at2.selectbox if s.label == "Depurazione extrarenale"][0].value == "CRRT"
    assert len(at2.session_state['storico_referto']['monitoraggi']) == 1


def test_json_farmaco_sbagliato_rifiutato():
    import io
    from pigato_bayes import storage
    import streamlit as st
    dati = storage.storico_vuoto('referto', 'Meropenem')
    ok, msg, _ = storage.carica('referto', 'Linezolid', io.BytesIO(json.dumps(dati).encode()))
    assert not ok and 'Meropenem' in msg
    dati = storage.storico_vuoto('bayes', 'Linezolid')
    ok, msg, _ = storage.carica('referto', 'Linezolid', io.BytesIO(json.dumps(dati).encode()))
    assert not ok
    del st


def _harness_una_volta(radice):
    import sys
    sys.path.insert(0, radice)
    import streamlit as st
    from pigato_bayes import referto_page as rp
    if 'init' not in st.session_state:
        st.session_state['init'] = True
        st.session_state['r_farmaco'] = 'linezolid'
    rp.render()


def test_cambio_farmaco_chiede_conferma():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness_una_volta, args=(str(RADICE),), default_timeout=60)
    at.run()
    [b for b in at.button if b.label == "Cambia farmaco"][0].click()
    at.run()
    assert not at.exception
    assert at.session_state['r_farmaco'] == 'linezolid'        # niente è cancellato prima della conferma
    [b for b in at.button if b.label == "Annulla"][0].click()
    at.run()
    assert at.session_state['r_farmaco'] == 'linezolid'
    [b for b in at.button if b.label == "Cambia farmaco"][0].click()
    at.run()
    [b for b in at.button if b.label == "Conferma"][0].click()
    at.run()
    assert not at.exception
    assert 'r_farmaco' not in at.session_state


def test_bibliografia_per_farmaco():
    agenti = {a['id']: a for a in json.loads((RADICE / 'pigato_bayes/data/tdm_targets.json').read_text())['agents']}
    b = rules.bibliografia('meropenem', 'css', agenti['meropenem'])
    assert len(b) == 3 and 'Crit Care. 2022;26:178' in b[0] and 'Expert Rev Clin Pharmacol' in b[1]
    assert 'Imani' in b[2]          # soglia di neurotossicità del meropenem
    assert any('Rybak' in x for x in rules.bibliografia('vancomycin', 'auc', agenti['vancomycin']))
    assert any('Bhavnani' in x for x in rules.bibliografia('daptomycin', 'auc', agenti['daptomycin']))
    assert any('ECPA' in agenti['linezolid']['tim'] for _ in [0]) and rules.bibliografia('linezolid', 'range', agenti['linezolid'])
    assert any('EUCAST' in x for x in rules.bibliografia('gentamicin', 'amino', agenti['gentamicin'], empirica=True))
    # ogni farmaco con una soglia di tossicità cita la fonte della soglia
    assert any('Hodiamont' in x for x in rules.bibliografia('gentamicin', 'amino', agenti['gentamicin']))
    assert any('Garreau' in x for x in rules.bibliografia('daptomycin', 'auc', agenti['daptomycin']))
    assert any('Ther Drug Monit' in x for x in rules.bibliografia('cefiderocol', 'css', agenti['cefiderocol']))
    assert not any('Ther Drug Monit' in x for x in rules.bibliografia('meropenem', 'css', agenti['meropenem']))
    for fid, r_ in R.items():
        if r_.get('tox') or r_.get('tox_auc') or r_.get('valle_tox') or r_.get('tmp'):
            assert rules.bibliografia(fid, r_['tipo'], agenti[fid]), fid


def test_limiti_delle_fasce_inclusi_come_nelle_fonti():
    c = rules.classifica_fasce
    assert c(10, rules.FASCE_CSS) == ('RIDUCI', -25)         # 10 x MIC: "8-10", non "> 10"
    assert c(8, rules.FASCE_CSS) == ('MANTIENI', 0)          # target "Css 4-8 x MIC"
    assert c(8.01, rules.FASCE_CSS) == ('RIDUCI', -25)
    assert c(4, rules.FASCE_CSS) == ('MANTIENI', 0)
    assert c(2, rules.FASCE_CSS) == ('AUMENTA', 25)
    assert c(30, R['teicoplanin']['fasce']) == ('MANTIENI', 0)   # "Cmin > 30: hold"
    assert c(30.1, R['teicoplanin']['fasce'])[0] == 'SOSPENDI'
    assert c(8, R['linezolid']['fasce']) == ('MANTIENI', 0)      # target "Cmin 2-8 mg/L"
    assert c(2, R['linezolid']['fasce']) == ('MANTIENI', 0)
    # Colistina: Horcajada 2016 scrive la soglia con ">=", quindi 2,42 e' gia' fuori target.
    col = R['colistin']
    assert col['target_incluso'] is False
    assert c(2.41, col['fasce'], target_incluso=False) == ('MANTIENI', 0)
    assert c(2.42, col['fasce'], target_incluso=False) == ('RIDUCI', -25)


def test_regole_identiche_a_gatti_2022_tabella1():
    """Gatti M et al. Crit Care 2022;26:178, tabella 1."""
    c = rules.classifica_fasce
    for r, atteso in [(1.9, ('AUMENTA', 50)), (3, ('AUMENTA', 25)), (6, ('MANTIENI', 0)),
                      (9, ('RIDUCI', -25)), (11, ('RIDUCI', -50))]:
        assert c(r, rules.FASCE_CSS) == atteso
    lzd = R['linezolid']['fasce']
    assert [c(x, lzd) for x in (0.5, 1.5, 5, 10, 16)] == [('AUMENTA', 50), ('AUMENTA', 25), ('MANTIENI', 0),
                                                         ('RIDUCI', -25), ('RIDUCI', -50)]
    flu = R['fluconazole']['fasce']
    assert [c(x, flu)[0] for x in (8, 25, 40, 60)] == ['AUMENTA', 'MANTIENI', 'RIDUCI', 'RIDUCI']
    assert c(60, flu)[1] == -50
    assert c(0.5, R['voriconazole']['fasce'])[0] == 'ACCORCIA INTERVALLO' and R['voriconazole']['tau_accorcia'] == 8
    assert c(9, R['voriconazole']['fasce'])[0] == 'SOSPENDI'
    assert c(0.5, R['posaconazole']['fasce'])[0] == 'ACCORCIA INTERVALLO' and R['posaconazole']['tau_accorcia'] == 12
    assert c(0.3, R['aciclovir']['fasce'])[0] == 'ACCORCIA INTERVALLO' and R['aciclovir']['tau_accorcia'] == 6
    assert c(0.3, R['ganciclovir-ganciclovir']['fasce'])[0] == 'ACCORCIA INTERVALLO'
    assert c(5.05, R['isavuconazole']['fasce'])[0] == 'RIDUCI'
    for f, tox in (('piperacillin-tazobactam', 361), ('meropenem', 64.2), ('cefepime', 36)):
        assert R[f]['tox'] == tox


# A 8 h la proposta di 750 mg/die supera il tetto delle schede (18 mg/kg/die, 720 mg su 40 kg):
# la proposta resta, con l'avviso di uscita dalla scheda tecnica da spuntare.
@pytest.mark.parametrize("tau,azione,regime", [(12, "ACCORCIA INTERVALLO", "200 mg ogni 8 h (600 mg/die)"),
                                               (8, "AUMENTA", "250 mg ogni 8 h (750 mg/die)")])
def test_voriconazolo_cmin_bassa(tau, azione, regime):
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('voriconazole', [('23/11/2026', 0.6)], str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TV")
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in {"Età (anni)": 12.0, "Peso (kg)": 40.0, "Altezza (cm)": 150.0, "Creatinina (mg/dL)": 0.5,
                 "Dose per somministrazione (mg)": 200.0, "Intervallo (h)": float(tau)}.items():
        _imposta(at, k, v)
    assert not at.exception
    az = [s for s in at.selectbox if s.label.startswith("Azione")][0].value
    assert az == azione
    _sblocca(at)
    testo = at.code[0].value
    assert regime in testo


def test_azolo_fuori_scheda_tecnica_cita_il_tdm():
    """Voriconazolo a 750 mg/die su 40 kg: oltre il tetto, con la nota sull'aumento guidato dal TDM."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('voriconazole', [('23/11/2026', 0.6)], str(RADICE)),
                               default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TV")
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in {"Età (anni)": 12.0, "Peso (kg)": 40.0, "Altezza (cm)": 150.0, "Creatinina (mg/dL)": 0.5,
                 "Dose per somministrazione (mg)": 200.0, "Intervallo (h)": 8.0}.items():
        _imposta(at, k, v)
    assert any("Fuori scheda tecnica" in w.value for w in at.warning)
    assert any("ogni 6–8 h" in w.value and "Gatti 2022" in w.value for w in at.warning)
    assert _sblocca(at)
    testo = at.code[0].value
    assert "Fuori scheda tecnica" in testo and "doppio della dose giornaliera" in testo


def test_referto_massa_muscolare_ridotta():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('meropenem', [('23/11/2026', 30.0)], str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("SMA1")
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in {"Età (anni)": 12.0, "Peso (kg)": 25.0, "Altezza (cm)": 140.0, "Creatinina (mg/dL)": 0.2,
                 "Cistatina C (mg/L, facoltativa)": 0.9, "Dose giornaliera (mg/die)": 3000.0, "MIC (mg/L)": 2.0}.items():
        assert _imposta(at, k, v), k
    [c for c in at.checkbox if c.label == "Massa muscolare ridotta"][0].check()
    [c for c in at.checkbox if c.label == "Glucocorticoidi sistemici"][0].check()
    at.run()
    assert not at.exception
    testo = at.code[0].value
    assert "CKiD U25 cistatina C, cistatina C 0,9 mg/L" in testo and "massa muscolare ridotta" in testo
    assert "eGFR stimata: 94 " in testo and "glucocorticoidi" in testo
    assert any("Glucocorticoidi" in w.value for w in at.warning)


# ------------------------------------------------------------------ livelli tossici
def test_pip_tazo_soglia_diversa_in_continua():
    # Quinton 2017: 157,2 mg/L in infusione continua; Imani 2017: Cmin 361 mg/L in intermittente
    v = val('piperacillin-tazobactam', {'conc': 200.0, 'tipo_livello': 'Css'}, mic=16)
    assert v['tox'] and 'neurotossicità' in v['tox'] and v['azione'] == 'RIDUCI'
    assert not val('piperacillin-tazobactam', {'conc': 200.0, 'tipo_livello': 'Cmin (valle)'}, mic=16)['tox']


def test_cefepime_soglia_intermittente_e_continua():
    assert val('cefepime', {'conc': 50.0, 'tipo_livello': 'Cmin (valle)'}, mic=8)['tox']      # > 36
    assert not val('cefepime', {'conc': 50.0, 'tipo_livello': 'Css'}, mic=8)['tox']           # < 63
    assert val('cefepime', {'conc': 70.0, 'tipo_livello': 'Css'}, mic=8)['tox']


def test_ceftazidima_soglia_78():
    assert not val('ceftazidime', {'conc': 70.0}, mic=8)['tox']
    assert val('ceftazidime', {'conc': 80.0}, mic=8)['azione'] == 'RIDUCI'
    assert val('ceftazidime', {'conc': 80.0}, mic=8)['tox']


def test_vancomicina_continua_auc_oltre_600_e_tossicita():
    # Css 35 → AUC24 840, oltre la soglia di tossicità di 600
    lv = {'mod': 'Infusione continua (Css)', 'conc': 35.0, 'auc': 35.0 * 24}
    v = val('vancomycin', lv, mic=2)
    assert v['tox'] and v['azione'] == 'RIDUCI'
    lv = {'mod': 'Infusione continua (Css)', 'conc': 22.0, 'auc': 22.0 * 24}
    assert not val('vancomycin', lv, mic=1)['tox']


def test_daptomicina_auc_oltre_939_e_tossicita():
    v = val('daptomycin', {'auc': 1000.0, 'cmin_est': 5.0, 'mod': 'Due livelli (picco e valle)'}, mic=0.25)
    assert v['tox'] and 'CPK' in v['tox']


def test_riga_soglia_tossicita_per_ogni_farmaco():
    for fid, r in R.items():
        txt, _ = rules.soglia_tox(r, True)
        assert txt, fid
        if r.get('tox'):
            assert 'mg/L' in txt, fid
        if r.get('tox_nd'):
            assert 'nessuna soglia' in txt, fid
    # nessun farmaco resta senza una dichiarazione esplicita (soglia o assenza di soglia)
    for fid, r in R.items():
        assert r.get('tox') or r.get('tox_auc') or r.get('tox_valle') or r.get('valle_tox') or r.get('tmp') \
            or r.get('tox_nd'), fid


def test_isavuconazolo_soglia_tox_allineata_alle_fasce():
    assert R['isavuconazole']['tox'] == 5
    assert val('isavuconazole', {'conc': 5.05})['tox']
    assert val('isavuconazole', {'conc': 5.05})['azione'] == 'RIDUCI'


# ------------------------------------------------------------------ prova sui casi pubblicati
# Gatti M, et al. Antibiotics 2022;11(12):1739 (PMC9774893), tabella 1: sei casi di P. aeruginosa DTR
# con fosfomicina in associazione. Per ogni caso la tabella pubblica MIC, dose, rapporto PK/PD
# raggiunto (già sulla frazione libera per i beta-lattamici) e l'aggiustamento deciso dai clinici.
CASI_GATTI_2022 = [
    # id,  MIC fosfo, fosfo AUC/MIC, azione fosfo, beta-lattamico, MIC, fCss/MIC, azione, avibactam fCss
    ('#1', 64, 92.0, 'No', 'cefiderocol', 1, 19.7, 'No', None),
    ('#2', 256, 32.4, 'No', 'avibactam-ceftazidime', 8, 5.9, 'No', 8.4),
    ('#3', 32, 471.4, 'Riduzione', 'cefiderocol', 2, 23.2, 'Riduzione', None),
    ('#4', 64, 180.2, 'No', 'cefiderocol', 8, 0.9, 'Aumento', None),
    ('#5', 32, 626.6, 'Riduzione', 'cefiderocol', 2, 6.3, 'No', None),
    ('#6', 32, 458.3, 'No', 'avibactam-ceftazidime', 8, 14.9, 'Riduzione', 27.6),
]
ATTESO = {'No': 'MANTIENI', 'Riduzione': 'RIDUCI', 'Aumento': 'AUMENTA'}


@pytest.mark.parametrize("caso", CASI_GATTI_2022, ids=[c[0] for c in CASI_GATTI_2022])
def test_riproduce_i_casi_di_gatti_2022(caso):
    cid, mic_fos, auc_mic_fos, az_fos, bl, mic_bl, r_bl, az_bl, avi = caso
    # 1) il rapporto calcolato dall'app coincide con quello pubblicato
    fu = R[bl]['fu']
    lv = {'conc': r_bl * mic_bl / fu, 'tipo_livello': 'Css'}
    if avi is not None:
        lv['comp'] = avi / R[bl]['comp']['fu']
    v = val(bl, lv, mic=mic_bl, gruppo='p_aeruginosa')
    assert v['r_plasma'] == pytest.approx(r_bl, rel=1e-3), cid
    v_fos = val('fosfomycin', {'auc': auc_mic_fos * mic_fos}, mic=mic_fos, gruppo='p_aeruginosa')
    assert v_fos['r_plasma'] == pytest.approx(auc_mic_fos, rel=1e-3), cid

    # 2) l'azione proposta coincide con quella pubblicata, salvo le eccezioni dichiarate sotto
    if cid != '#1':
        assert v['azione'] == ATTESO[az_bl], (cid, v['azione'], az_bl)
    else:
        # caso #1: con fCss/MIC 19,7 la regola della fonte darebbe una riduzione del 50%, ma gli autori
        # non la applicarono (le fasce sono "a rough guide", la dose era già la minima di cefiderocol).
        assert v['azione'] == 'RIDUCI'
    if cid == '#2':
        # fAUC/MIC 32,4 con MIC 256: l'app propone un aumento, gli autori lasciarono la dose invariata
        # (16 g/die già elevata, efficacia affidata all'associazione).
        assert v_fos['azione'] == 'AUMENTA'
    else:
        # Negli altri casi l'app propone di mantenere: coincide con la decisione pubblicata in #1, #4 e #6.
        # In #3 e #5 i clinici ridussero la dose, ma la fonte non pubblica un limite superiore di
        # fAUC/MIC per la fosfomicina, quindi la riduzione non è riproducibile da una regola.
        assert v_fos['azione'] == 'MANTIENI', cid


def test_valori_assunti_dichiarati_nel_referto():
    """Istruzioni del progetto: ogni valore assunto perché la fonte non lo dà va dichiarato."""
    for fid in ('isavuconazole', 'tobramycin', 'amikacin', 'gentamicin', 'fosfomycin', 'ceftaroline'):
        assert rules.valori_assunti(R[fid]), fid
    assert rules.valori_assunti(R['meropenem']) is None
    # Colistina: la soglia è il cut-off validato di Horcajada 2016, quindi non è un valore assunto.
    assert rules.valori_assunti(R['colistin']) is None
    assert R['colistin']['tox'] == 2.42


# ------------------------------------------------------------------ Gatti & Pea 2023: tempi e avvertenze
_AG = {a['id']: a for a in json.loads((RADICE / 'pigato_bayes/data/tdm_targets.json').read_text())['agents']}


@pytest.mark.parametrize("fid,eta,azione,tox,atteso", [
    ('meropenem', 8, 'MANTIENI', False, 'fra 48 ore'),
    ('meropenem', 8, 'AUMENTA', False, 'fra 24 ore'),
    ('meropenem', 40, 'MANTIENI', False, 'fra 48–72 ore'),
    ('fosfomycin', 8, 'MANTIENI', False, 'fra 48 ore'),
    ('fosfomycin', 8, 'AUMENTA', False, 'fra 24 ore'),
    ('linezolid', 8, 'RIDUCI', True, 'fra 48 ore'),
    ('fluconazole', 8, 'MANTIENI', False, 'fra 72 ore'),
    ('fluconazole', 40, 'MANTIENI', False, 'fra 48–72 ore'),
    ('voriconazole', 8, 'MANTIENI', False, 'fra 3–4 giorni'),
    ('voriconazole', 8, 'RIDUCI', True, 'fra 24–48 ore'),
    ('posaconazole', 40, 'RIDUCI', False, 'fra 24–48 ore'),
    ('isavuconazole', 8, 'RIDUCI', True, 'fra 4–7 giorni'),
    ('dalbavancin', 40, 'MANTIENI', False, 'fra 20–25 giorni'),
    ('vancomycin', 8, 'MANTIENI', False, 'alla prossima occasione utile'),
])
def test_ricontrollo_tabelle_gatti_pea(fid, eta, azione, tox, atteso):
    """Expert Rev Clin Pharmacol 2023;16:1035-1051, tabelle 1-4."""
    testo, assunto = rules.ricontrollo(_AG[fid], eta, azione, tox)
    assert testo.startswith(atteso) and assunto is None


def test_ricontrollo_sottoesposto_dai_controlli_successivi():
    for fid in ('meropenem', 'fosfomycin'):
        assert rules.ricontrollo(_AG[fid], 8, 'AUMENTA', primo=False)[0].startswith('fra 48 ore')
    assert rules.chiede_primo_controllo(_AG['meropenem'], 8)
    assert not rules.chiede_primo_controllo(_AG['meropenem'], 40)
    assert not rules.chiede_primo_controllo(_AG['linezolid'], 8)


def test_primo_controllo_nel_referto():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('meropenem', [('23/11/2026', 2.0)], str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST01")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in {"Età (anni)": 8.0, "Peso (kg)": 26.0, "Altezza (cm)": 128.0, "Creatinina (mg/dL)": 0.4,
                 "Dose giornaliera (mg/die)": 3000.0, "MIC (mg/L)": 2.0}.items():
        assert _imposta(at, k, v), k
    _sblocca(at)
    assert not at.exception, [e.value for e in at.exception]
    casella = lambda: [c for c in at.checkbox if c.label.startswith("Primo controllo")][0]
    assert casella().value is True and "Ricontrolla dosaggio fra 24 ore" in at.code[0].value
    # registrare la consulenza non cambia il referto appena scritto
    [b for b in at.button if b.label.startswith("Registra")][0].click()
    at.run()
    assert casella().value is True and "fra 24 ore" in at.code[0].value
    assert at.session_state['storico_referto']['monitoraggi'][0]['primo_controllo'] is True
    casella().uncheck()
    at.run()
    assert "Ricontrolla dosaggio fra 48 ore" in at.code[0].value


def test_ricontrollo_senza_tempo_pediatrico_dichiarato():
    for fid in ('levofloxacin', 'ciprofloxacin', 'dalbavancin'):
        assert 'adulto' in rules.ricontrollo(_AG[fid], 8)[1]
        assert rules.ricontrollo(_AG[fid], 40)[1] is None


def test_crrt_alta_intensita_sottoespone_i_beta_lattamici():
    """Gatti & Pea 2023, p. 1041 e tabelle 1 e 3."""
    for a in _AG.values():
        for parte in a['drv_it'].split(';'):
            if 'CRRT ad alta intensità' in parte:
                assert 'sottoesposizione' in parte and 'sovraesposizione' not in parte, a['id']


def test_avvertenze():
    av = rules.avvertenze
    assert 'sola creatinina' in av(_AG['meropenem'], 'MANTIENI', aki=True)[0]
    # con livello alto la riduzione resta: l'avvertenza chiede di rivalutare presto
    t = av(_AG['meropenem'], 'RIDUCI', aki=True)[0]
    assert 'livello misurato' in t and 'non ridurre' not in t
    assert av(_AG['linezolid'], 'MANTIENI', aki=True) == []
    assert 'sottoesposizione' in av(_AG['daptomycin'], albumina=2.4)[0]
    assert av(_AG['daptomycin'], albumina=2.5) == [] and av(_AG['meropenem'], albumina=1.8) == []
    assert rules.ricontrollo(_AG['meropenem'], 40, 'MANTIENI', aki=True)[0].startswith('fra 24 ore')


def test_avvertenze_nel_referto():
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('teicoplanin', [('23/11/2026', 18.0)], str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST01")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in {"Età (anni)": 8.0, "Peso (kg)": 26.0, "Altezza (cm)": 128.0, "Creatinina (mg/dL)": 1.4,
                 "Albumina (g/dL, facoltativa)": 2.1, "Dose per somministrazione (mg)": 260.0}.items():
        assert _imposta(at, k, v), k
    [c for c in at.checkbox if c.label.startswith("Danno renale acuto")][0].check()
    at.run()
    assert not at.exception, [e.value for e in at.exception]
    testo = at.code[0].value
    assert testo.count("- Avvertenza:") == 2 and "albumina 2,1 g/dL" in testo
    assert "10.1080/17512433.2023.2274984" in testo
    [b for b in at.button if b.label.startswith("Registra")][0].click()
    at.run()
    m = at.session_state['storico_referto']['monitoraggi'][0]
    assert m['albumina'] == 2.1 and m['aki_sepsi_48h'] is True


@pytest.mark.parametrize('picco, mic, atteso', [
    (27.0, 1.0, 'MANTIENI'), (20.0, 0.5, 'MANTIENI'), (40.0, 1.0, 'MANTIENI'),
    (19.0, 0.5, 'AUMENTA'), (41.0, 1.0, 'RIDUCI'),
    (25.0, 4.0, 'AUMENTA'),                     # sotto 10 volte la MIC anche se in 20-40
    (27.0, None, 'MANTIENI'),
])
def test_tobramicina_in_fibrosi_cistica_segue_il_picco_20_40(picco, mic, atteso):
    v = rp._valuta('amino', R['tobramycin'], {'picco': picco, 'valle': 0.3}, mic, None, 'sistemico', 380, None,
                   '—', 'tobramycin', 12, fibrosi=True)
    assert v['azione'] == atteso
    # la valle alta prevale sempre
    assert rp._valuta('amino', R['tobramycin'], {'picco': picco, 'valle': 2.5}, mic, None, 'sistemico', 380, None,
                      '—', 'tobramycin', 12, fibrosi=True)['azione'] == 'ALLUNGA INTERVALLO'


def test_senza_fibrosi_cistica_la_regola_degli_aminoglicosidi_non_cambia():
    for fid in ('tobramycin', 'gentamicin', 'amikacin'):
        for picco in (5.0, 11.0, 27.0):
            lv = {'picco': picco, 'valle': 0.3}
            atteso = val(fid, lv, mic=1.0)['azione']
            assert atteso == ('AUMENTA' if picco < R[fid]['picco_mic'] else 'RIDUCI' if picco > 12 else 'MANTIENI')


def test_avvertenza_resistenza_fosfomicina_solo_in_target_basso_su_s_aureus():
    av = lambda x, g='s_aureus', f='fosfomycin': rules.avvertenze(_AG[f], 'MANTIENI', fauc_mic=x, gruppo=g)
    assert 'Noel 2020' in av(20)[0] and 'Noel 2020' in av(40)[0]
    assert av(19.9) == [] and av(40.1) == [] and av(None) == []
    assert av(30, 'p_aeruginosa') == [] and av(30, f='meropenem') == []


def _referto_fosfomicina(css, mic, gruppo, empirica=False):
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('fosfomycin', [], str(RADICE)), default_timeout=60).run()
    at.text_input(key='r_codice').input("TEST01").run()
    at.selectbox(key='r_sesso').set_value("Maschio").run()
    for k, v in {"Età (anni)": 8.0, "Peso (kg)": 26.0, "Altezza (cm)": 128.0, "Creatinina (mg/dL)": 0.45,
                 "Dose giornaliera (mg/die)": 7800.0, "Css (mg/L)": css}.items():
        assert _imposta(at, k, v), k
    at.selectbox(key='r_gruppo').set_value(gruppo).run()
    if empirica:
        at.radio(key='r_empirica').set_value("Empirica (breakpoint EUCAST)").run()
        assert any("necessaria la MIC misurata" in c.value for c in at.caption)
    assert _imposta(at, "MIC (mg/L)", mic)
    _sblocca(at)
    assert not at.exception, [e.value for e in at.exception]
    return at.code[0].value


@pytest.mark.parametrize('css, mic, gruppo, avviso', [
    (40.0, 32.0, 's_aureus', True),          # 30: in target, con avvertenza
    (100.0, 32.0, 's_aureus', False),        # 75
    (40.0, 32.0, 'p_aeruginosa', False),    # 30: sotto target, aumento
])
def test_fosfomicina_patogeni_con_target_senza_breakpoint(css, mic, gruppo, avviso):
    """S. aureus e P. aeruginosa hanno un target ma nessun breakpoint EUCAST: si scelgono comunque."""
    testo = _referto_fosfomicina(css, mic, gruppo)
    assert ("massimo sviluppo di resistenza di S. aureus" in testo) is avviso
    assert ("aumentare" in testo) is (gruppo == 'p_aeruginosa')


def test_fosfomicina_empirica_senza_breakpoint_chiede_la_mic():
    assert "terapia empirica" not in _referto_fosfomicina(100.0, 8.0, 's_aureus', empirica=True)


def _harness_scelta(radice, modulo):
    import importlib
    import sys
    sys.path.insert(0, radice)
    importlib.import_module(f'pigato_bayes.{modulo}').render()


@pytest.mark.parametrize('modulo, bottone', [('bayes_page', "Seleziona daptomicina"),
                                             ('referto_page', "Vancomicina")])
def test_la_pagina_di_scelta_spiega_come_caricare_lo_storico(modulo, bottone):
    """Prima della scelta la pagina dice come arrivare allo storico; dopo, la riga lascia il posto alla barra."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness_scelta, args=(str(RADICE), modulo), default_timeout=60).run()
    assert any("Storico JSON caricabile" in x.value for x in at.caption)
    [b for b in at.button if b.label == bottone][0].click()
    at.run()
    assert not at.exception
    assert not any("Storico JSON caricabile" in x.value for x in at.caption)
    assert at.text_input(key=f'{modulo[0]}_codice')
    assert not at.sidebar.children
# ------------------------------------------- cefazolina, ceftriaxone e oxacillina
def val_alb(fid, conc, mic, albumina=None, **kw):
    return rp._valuta(R[fid]['tipo'], R[fid], {'conc': conc, 'tipo_livello': 'Cmin'}, mic,
                      kw.get('kp'), kw.get('sede', 'sistemico'), 1000, None, kw.get('gruppo', '—'),
                      fid, kw.get('eta'), albumina)


def test_legame_saturabile_frazione_libera_non_fissa():
    """
    De Cock 2017 (cefazolina) e Coffey/Tang 2026 (ceftriaxone): un solo sito di legame.
    La frazione libera cresce con la concentrazione totale e quando l'albumina scende:
    è il motivo per cui non si può ricavare la libera dalla totale con una percentuale fissa.
    """
    cu40, fu40, alb, assunta = rules.concentrazione_libera(40, 39, 'cefazolina')
    cu100, fu100, _, _ = rules.concentrazione_libera(100, 39, 'cefazolina')
    assert (alb, assunta) == (39.0, False)
    assert cu40 == pytest.approx(9.22, abs=0.05) and fu40 == pytest.approx(0.231, abs=0.003)
    assert fu100 == pytest.approx(0.280, abs=0.003)          # sale con la concentrazione
    assert rules.concentrazione_libera(40, 20, 'cefazolina')[1] > fu40     # sale se l'albumina scende
    # la frazione libera della cefazolina nel bambino è molto più alta del 15-20% dell'adulto
    assert fu40 > 0.20
    # inverso: totale necessaria per una libera di 8 mg/L (4 x MIC 2)
    assert rules.totale_per_libera(8, 39, 'cefazolina') == pytest.approx(35.2, abs=0.2)
    assert rules.concentrazione_libera(rules.totale_per_libera(8, 25, 'cefazolina'), 25,
                                       'cefazolina')[0] == pytest.approx(8, abs=0.01)


def test_ceftriaxone_riproduce_le_turnier_2019():
    """
    Prova su un risultato pubblicato (Le Turnier 2019, tab. 1): sull'intera coorte la valle
    totale mediana era 52,60 mg/L e la libera mediana 3,30 mg/L.
    Il modello, con albumina normale, dà 3,24 mg/L: scarto −1,8%.
    Nel sottogruppo con neurotossicità (totale 70,00, libera 13,32) il modello dà 4,60 mg/L,
    cioè un terzo dell'osservato: quei pazienti avevano insufficienza renale e albumina bassa,
    che l'articolo non riporta. Lo scarto resta dichiarato qui, non corretto nel codice.
    """
    assert rules.concentrazione_libera(52.60, 45, 'ceftriaxone')[0] == pytest.approx(3.30, rel=0.03)
    assert rules.concentrazione_libera(70.00, 45, 'ceftriaxone')[0] == pytest.approx(4.60, abs=0.1)
    # con albumina 20 g/L il modello si avvicina al sottogruppo, ma resta sotto
    assert 8 < rules.concentrazione_libera(70.00, 20, 'ceftriaxone')[0] < 13.32


def test_cefazolina_fasce_sul_target_della_fonte():
    """Guilhaumou 2019: libera ≥ 4 × MIC, MIC di riferimento 2 (ECOFF di S. aureus)."""
    v = val_alb('cefazolin', 40.0, 2, albumina=39)
    assert v['r_plasma'] == pytest.approx(4.6, abs=0.1) and v['azione'] == 'MANTIENI'
    assert v['c_libera'] == pytest.approx(9.22, abs=0.05) and v['legame'] == 'cefazolina'
    assert val_alb('cefazolin', 20.0, 2, albumina=39)['azione'] == 'AUMENTA'
    assert val_alb('cefazolin', 80.0, 2, albumina=39)['azione'] == 'RIDUCI'


def test_cefazolina_e_ceftriaxone_soglia_100_sulla_totale():
    """Le soglie sono sulla concentrazione TOTALE, il rapporto con la MIC sulla libera."""
    v = val_alb('cefazolin', 110.0, 2, albumina=39)
    assert v['tox'] and v['azione'] == 'RIDUCI' and '110' in v['tox']
    assert not val_alb('cefazolin', 95.0, 2, albumina=39)['tox']
    assert val_alb('ceftriaxone', 110.0, 0.5, albumina=45)['tox']
    for fid in ('cefazolin', 'ceftriaxone'):
        assert R[fid]['tox_debole'] and rules.valori_assunti(R[fid])
        assert 'evidenza limitata' in rules.soglia_tox(R[fid], False)[0]


def test_oxacillina_frazione_fissa_dichiarata_e_nessuna_soglia():
    v = val_alb('oxacillin', 30.0, 0.5)
    assert v['fu'] == 0.10 and v['c_libera'] == pytest.approx(3.0) and not v.get('legame')
    assert v['r_plasma'] == pytest.approx(6.0) and v['azione'] == 'MANTIENI'
    txt, nota = rules.soglia_tox(R['oxacillin'], False)
    assert 'nessuna soglia' in txt and 'transaminasi' in txt
    assert 'Neuville 2017' in nota and 'Maraqa 2002' in nota
    assert '10%' in rules.valori_assunti(R['oxacillin']) and 'cloxacillina' in rules.valori_assunti(R['oxacillin'])


def test_albumina_mancante_usa_il_riferimento_e_lo_dichiara():
    v = val_alb('ceftriaxone', 50.0, 0.5, albumina=None)
    assert v['albumina_assunta'] and v['albumina'] == 45.0
    r = rp._componi_referto('Ceftriaxone', {}, 'sistemico', '', v['azione'], R['ceftriaxone'],
                            {'registro': [], 'tipo_livello': 'Cmin'}, 'Intermittente', 2000, 'mg', False,
                            20, None, 'Nessuna', None, v, 0.5, False, False, 'commento', '', None, 8)
    assert "assunta l'albumina di riferimento" in r
    assert 'Concentrazione libera stimata' in r and 'legame proteico saturabile' in r
    assert 'Soglia di tossicità' in r


def test_ecoff_dove_eucast_non_da_il_breakpoint():
    """
    EUCAST v16.1 non pubblica breakpoint di MIC per gli stafilococchi con queste tre molecole:
    la sensibilità si deduce dalla cefoxitina. In empirica il referto usa l'ECOFF e lo dichiara.
    """
    bp = json.loads((RADICE / 'pigato_bayes' / 'data' / 'breakpoints.json').read_text(encoding='utf-8'))
    for fid, ecoff in (('cefazolin', 2.0), ('ceftriaxone', 0.5), ('oxacillin', 0.5)):
        g = bp['farmaci'][fid]['s_aureus']
        assert g['R'] is None and g['S'] is None and g['ecoff'] == ecoff
        assert 'cefoxitina' in g['nota']
        assert R[fid]['ecoff'] == ecoff
    # ceftriaxone: le voci numeriche coincidono con la v16.1
    assert bp['farmaci']['ceftriaxone']['enterobacterales'] == {'S': 1, 'R': 2, 'R_men': 1,
                                                                'nota': 'Meningite: S ≤ 1, R > 1.'}
    assert bp['farmaci']['ceftriaxone']['h_influenzae'] == {'S': 0.125, 'R': 0.125}
    assert bp['farmaci']['ceftriaxone']['s_pneumoniae']['R_men'] == 0.5
    # cefazolina: solo vie urinarie, nessuna categoria S
    cz = bp['farmaci']['cefazolin']['enterobacterales']
    assert (cz['S'], cz['R']) == (0.001, 4) and 'origine urinaria' in cz['nota']


def test_base_del_kp_scritta_in_chiaro():
    """Il referto dice se il Kp rapporta concentrazioni totali o quote libere."""
    pen = json.loads((RADICE / 'pigato_bayes/data/penetration.json').read_text())
    totale = {'sites': {'bone': {'kp': {'min': 0.1, 'typ': 0.2, 'max': 0.7, 'basis': 'total'}, 'q': 'measured'}}}
    kp, info, base, fluido = rp._penetrazione(totale, 'bone', 40.0, pen)
    assert not fluido and "base concentrazione totale nel sito su totale nel plasma" in info
    libero = {'sites': {'cns': {'kp': {'min': 0.1, 'typ': 0.2, 'max': 0.7, 'basis': 'free'}, 'q': 'measured'}}}
    kp, info, base, fluido = rp._penetrazione(libero, 'cns', 6.0, pen)
    assert kp == 0.2 and base == 'free' and not fluido
    assert "base quota libera nel sito su quota libera nel plasma" in info
    # il liquor e l'ELF sono privi di proteine: il referto lo dice, perché lì il Kp totale/totale
    # non va moltiplicato di nuovo per la frazione libera del plasma
    kp, info, base, fluido = rp._penetrazione(pen['molecules']['Cefepime'], 'cns', 40.0, pen)
    assert fluido and base == 'total' and "già tutta libera" in info


def test_voce_senza_kp_porta_comunque_il_suo_testo():
    """Dove il Kp manca, il referto dice perché manca invece della sola frase fissa."""
    pen = json.loads((RADICE / 'pigato_bayes/data/penetration.json').read_text())
    kp, info, base, fluido = rp._penetrazione(pen['molecules']['Ciprofloxacin'], 'abdomen', 40.0, pen)
    assert kp is None and "evidenza: nessun dato" in info
    assert "liquido peritoneale" in info
    kp, info, base, fluido = rp._penetrazione({'sites': {}}, 'bone', 40.0, pen)
    assert kp is None and info == "Nessun dato di penetrazione per questa sede." and base is None


def test_kp_libero_moltiplica_la_quota_libera():
    """Con un Kp libero/libero la concentrazione al sito parte dalla libera, non dalla totale."""
    v = rp._valuta('css', R['cefazolin'], {'conc': 60.0, 'tipo_livello': 'Css'}, 2.0, 0.18, 'cns',
                   2000, None, 'staphylococcus_aureus', 'cefazolin', 6.0, 2.5 * 10, kp_libero=True)
    assert v['sito_libero'] and abs(v['c_sito'] - v['c_libera'] * 0.18) < 1e-9
    assert abs(v['r_sito'] - v['c_sito'] / 2.0) < 1e-9
    tot = rp._valuta('css', R['cefazolin'], {'conc': 60.0, 'tipo_livello': 'Css'}, 2.0, 0.18, 'cns',
                     2000, None, 'staphylococcus_aureus', 'cefazolin', 6.0, 2.5 * 10)
    # il rapporto non cambia, perché (c x fu) x Kp = (c x Kp) x fu; cambia la concentrazione mostrata
    assert abs(tot['r_sito'] - v['r_sito']) < 1e-9 and tot['c_sito'] > v['c_sito']
    assert not tot.get('sito_libero')


def _percorso_amino(fid, paziente, dose_som, picco, valle, tau=24.0):
    """Percorso minimo di un aminoglicoside fino al referto."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(fid, [], str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST01")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in paziente.items():
        assert _imposta(at, k, v), k
    assert _imposta(at, "Dose per somministrazione (mg)", dose_som)
    assert _imposta(at, "Intervallo (h)", tau)
    assert _imposta(at, "Picco 30 min dopo fine infusione (mg/L)", picco)
    assert _imposta(at, "Valle prima della dose (mg/L)", valle)
    if fid == 'ceftriaxone':                    # albumina obbligatoria
        assert _imposta(at, "Albumina (g/dL)", 4.5)
    if not [w for w in at.number_input if w.label == "MIC (mg/L)"][0].value:
        _imposta(at, "MIC (mg/L)", 1.0)
    _sblocca(at)
    assert not at.exception, [e.value for e in at.exception]
    return at, [c.value for c in at.code][0]


BAMBINO = {"Età (anni)": 8.0, "Peso (kg)": 26.0, "Altezza (cm)": 128.0, "Creatinina (mg/dL)": 0.4}


def test_referto_tobramicina_cambia_con_la_casella_fibrosi_cistica():
    at, testo = _percorso_amino('tobramycin', BAMBINO, 260.0, 27.0, 0.3)
    assert "RIDUCI" in testo.splitlines()[0]
    at.checkbox(key='r_fibrosi').check()
    at.run()
    _sblocca(at)
    testo = at.code[0].value
    assert "MANTIENI" in testo.splitlines()[0] and "260 mg/die" in testo
    assert "Picco di tobramicina pari a 27 mg/L (obiettivo in fibrosi cistica 20–40 mg/L" in testo


def test_tetto_nel_referto_di_consulenza():
    """Gentamicina, 26 kg: +25% porta a 7,7 mg/kg/die, oltre il tetto delle schede (7,5)."""
    at, testo = _percorso_amino('gentamicin', BAMBINO, 160.0, 5.0, 0.3)
    assert "- Tetto di dose: 195 mg/die (7,5 mg/kg/die)" in testo
    assert "Fuori scheda tecnica" in testo and "200 mg/die" in testo
    nd = [w for w in at.number_input if w.label.startswith("Nuova dose giornaliera")][0]
    assert nd.value == 200.0            # la dose proposta resta quella del target


def test_tetto_dichiarato_anche_quando_non_limita():
    at, testo = _percorso_amino('gentamicin', BAMBINO, 160.0, 12.0, 0.3)
    assert "- Tetto di dose: 195 mg/die (7,5 mg/kg/die)" in testo
    assert "limitata dal tetto" not in testo


def test_fibrosi_cistica_nel_referto_di_consulenza():
    """Tobramicina: 7 mg/kg di norma, 10 mg/kg dichiarando la fibrosi cistica."""
    at, testo = _percorso_amino('tobramycin', BAMBINO, 160.0, 5.0, 0.3)
    assert "- Tetto di dose: 182 mg/die (7 mg/kg/die)" in testo
    [c for c in at.checkbox if c.label == "Fibrosi cistica"][0].set_value(True)
    at.run()
    testo = [c.value for c in at.code][0]
    assert "260 mg/die (10 mg/kg/die)" in testo and "fibrosi cistica" in testo


def test_farmaco_senza_dose_nelle_schede_non_ha_tetto():
    """Il tetto esiste solo dove le schede danno una dose: aztreonam-avibactam non ne ha in pediatria."""
    from pigato_bayes import models
    assert models.tetto_dose_die('avibactam-aztreonam', 8 * 365, 26.0)[0] is None
    assert models.tetto_dose_die('avibactam-aztreonam', 40 * 365, 70.0)[0] == pytest.approx(6000.0)


def test_tutti_i_farmaci_del_referto_hanno_un_tetto_nell_adulto():
    """Ogni farmaco del referto ha una dose massima nell'adulto."""
    from pigato_bayes import models
    senza = [fid for fid in AGENTI if models.tetto_dose_die(fid, 40 * 365, 70.0)[0] is None]
    assert senza == []


def test_dose_oltre_il_tetto_resta_possibile_e_tracciata():
    """Il tetto non vincola: chi compila il referto può superarlo, spuntando l'avviso."""
    at, _ = _percorso_amino('gentamicin', BAMBINO, 160.0, 5.0, 0.3)
    nd = [w for w in at.number_input if w.label.startswith("Nuova dose giornaliera")][0]
    nd.set_value(300.0)
    at.run()
    assert not [c for c in at.code], "senza la spunta il referto non si vede"
    assert _sblocca(at)
    assert not at.exception, [e.value for e in at.exception]
    testo = [c.value for c in at.code][0]
    assert "Fuori scheda tecnica: la dose scelta, 300 mg/die" in testo
    assert "195 mg/die" in testo and "scelta di chi compila il referto" in testo


def _percorso_ceftriaxone(paziente, dose_die, cmin, mic=0.5, albumina=4.5):
    """Percorso minimo del ceftriaxone fino al referto."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('ceftriaxone', [('20/11/2026', cmin), ('23/11/2026', cmin)],
                                               str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST01")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in paziente.items():
        assert _imposta(at, k, v), k
    # l'albumina è obbligatoria per il ceftriaxone: 4,5 g/dL è il valore che l'app assumeva
    # prima, così le attese numeriche di questi test restano confrontabili
    if albumina is not None:
        assert _imposta(at, "Albumina (g/dL)", albumina)
    assert _imposta(at, "Dose giornaliera (mg/die)", dose_die)
    _imposta(at, "MIC (mg/L)", mic)
    _sblocca(at)
    assert not at.exception, [e.value for e in at.exception]
    referti = [c.value for c in at.code]
    assert referti, [i.value for i in at.info]
    return at, referti[0]


def test_tetto_del_ceftriaxone_nel_referto_di_consulenza():
    """26 kg: il tetto è 100 mg/kg/die, cioè 2600 mg/die."""
    at, testo = _percorso_ceftriaxone(BAMBINO, 2000.0, 5.0)
    assert "- Tetto di dose: 2600 mg/die" in testo


def test_tetto_del_ceftriaxone_avvisa_senza_limitare():
    """Valle libera sotto 2 × MIC: +50% porta a 3000 mg/die, oltre il tetto di 2600."""
    at, testo = _percorso_ceftriaxone(BAMBINO, 2000.0, 1.0)
    assert "Fuori scheda tecnica" in testo and "3000 mg/die" in testo
    nd = [w for w in at.number_input if w.label.startswith("Nuova dose giornaliera")][0]
    assert nd.value == 3000.0


def _apri(fid):
    """Apre il referto di un farmaco fino ai campi del paziente."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(fid, [], str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST01")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    return at


def test_livelli_incoerenti_avvisano_e_chiedono_la_spunta():
    """Gentamicina con valle più alta del picco: senza la spunta non si vede né valutazione né referto."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('gentamicin', [], str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST01")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in BAMBINO.items():
        assert _imposta(at, k, v), k
    assert _imposta(at, "Dose per somministrazione (mg)", 160.0)
    assert _imposta(at, "Picco 30 min dopo fine infusione (mg/L)", 0.4)
    assert _imposta(at, "Valle prima della dose (mg/L)", 5.0)
    avvisi = [w.value for w in at.warning]
    assert any("Livelli incoerenti fra loro" in a and "non è più bassa del picco" in a for a in avvisi), avvisi
    assert not at.code, "senza la spunta il referto non deve comparire"
    assert _sblocca(at)
    testo = [c.value for c in at.code][0]
    assert "- Livelli incoerenti fra loro: la valle" in testo


def test_due_livelli_troppo_vicini_non_danno_emivita():
    """Vancomicina, picco e valle che differiscono del 4%: l'emivita non è stimabile."""
    at = _apri('vancomycin')
    for k, v in BAMBINO.items():
        assert _imposta(at, k, v), k
    assert _imposta(at, "Dose per somministrazione (mg)", 400.0)
    assert _imposta(at, "Picco (mg/L)", 25.0)
    assert _imposta(at, "Valle (mg/L)", 24.0)
    avvisi = [w.value for w in at.warning]
    assert any("meno dell'errore analitico assunto (10%)" in a for a in avvisi), avvisi
    assert not at.code
    if not [w for w in at.number_input if w.label == "MIC (mg/L)"][0].value:
        _imposta(at, "MIC (mg/L)", 1.0)
    assert _sblocca(at)
    assert "- Livelli incoerenti fra loro: i due livelli differiscono del 4%" in [c.value for c in at.code][0]


def test_livelli_coerenti_non_avvisano():
    at = _apri('vancomycin')
    for k, v in BAMBINO.items():
        assert _imposta(at, k, v), k
    assert _imposta(at, "Dose per somministrazione (mg)", 400.0)
    assert _imposta(at, "Picco (mg/L)", 30.0)
    assert _imposta(at, "Valle (mg/L)", 8.0)
    assert not any("Livelli incoerenti" in w.value for w in at.warning)


def test_coerenza_due_livelli_casi():
    from pigato_bayes import rules
    assert rules.coerenza_due_livelli(30.0, 1.0, 8.0, 7.5, 8.0, 0.5) == []
    assert rules.coerenza_due_livelli(None, 1.0, 8.0, 7.5, 8.0, 0.5) == []
    assert "stessa ora" in rules.coerenza_due_livelli(30.0, 1.0, 8.0, 1.0, 8.0, 0.5)[0]
    assert "prima del picco" in rules.coerenza_due_livelli(30.0, 7.5, 8.0, 1.0, 8.0, 0.5)[0]
    assert "durante l'infusione" in rules.coerenza_due_livelli(30.0, 0.5, 8.0, 7.5, 8.0, 2.0)[0]
    assert "non è più bassa del picco" in rules.coerenza_due_livelli(8.0, 1.0, 30.0, 7.5, 8.0, 0.5)[0]
    assert "errore analitico" in rules.coerenza_due_livelli(30.0, 1.0, 28.0, 7.5, 8.0, 0.5)[0]


def test_pk_attesa_copre_tutti_i_farmaci_del_referto():
    """Ogni farmaco del referto ha clearance e volume attesi, o è dichiarato senza."""
    from pigato_bayes import models
    bayesiani = {'daptomycin', 'ciprofloxacin', 'ceftriaxone', 'dalbavancin', 'gentamicin',
                 'amikacin', 'tobramycin'}
    senza = [fid for fid in R if fid not in models.PK_ATTESA and fid not in bayesiani]
    assert senza == [], senza
    for fid, d in models.PK_ATTESA.items():
        assert d.get('fonte'), fid
        assert d.get('cl') is not None or d.get('calcolo'), f"{fid} senza clearance e senza motivo"


def _percorso_css(fid, livelli, paziente, dose_die, continua=True):
    """Percorso di un farmaco di tipo css (livelli dalla tabella) fino al referto."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=(fid, livelli, str(RADICE)), default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST01")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in paziente.items():
        assert _imposta(at, k, v), k
    if continua:
        [x for x in at.selectbox if x.label == "Somministrazione"][0].set_value("Infusione continua")
        at.run()
    assert _imposta(at, "Dose giornaliera (mg/die)" if continua else "Dose per somministrazione (mg)",
                    dose_die)
    if not [w for w in at.number_input if w.label == "MIC (mg/L)"][0].value:
        _imposta(at, "MIC (mg/L)", 2.0)
    return at


ADULTO = {"Età (anni)": 62.0, "Peso (kg)": 78.0, "Altezza (cm)": 174.0, "Creatinina (mg/dL)": 0.9}


def test_livello_impossibile_per_la_dose_avvisa():
    """Meropenem in continua, Css 0,4 mg/L con 6 g/die: molto meno di quanto la dose può dare."""
    at = _percorso_css('meropenem', [('23/11/2026', 0.4)], ADULTO, 6000.0)
    avvisi = [w.value for w in at.warning]
    assert any("fuori dall'intervallo compatibile con la dose" in a for a in avvisi), avvisi
    assert not at.code
    assert _sblocca(at)
    testo = [c.value for c in at.code][0]
    assert "- Clearance attesa per questo paziente:" in testo
    assert "- Livello fuori da quanto la dose può dare: La Css misurata, 0,4 mg/L" in testo


def test_livello_a_target_non_avvisa():
    at = _percorso_css('meropenem', [('23/11/2026', 16.0)], ADULTO, 6000.0)
    assert not any("intervallo compatibile con la dose" in w.value for w in at.warning)
    assert "- Clearance attesa per questo paziente:" in [c.value for c in at.code][0]


def test_concentrazione_attesa_in_continua_e_quattro_volte_la_clearance():
    """In infusione continua l'intervallo dipende solo dalla clearance, quindi è ±4 volte."""
    from pigato_bayes import models
    cl, v, fonte, _ = models.pk_attesa('meropenem', 70.0, 55)
    assert "eMC 5067" in fonte
    basso, alto = models.concentrazione_attesa(cl, v, 2000.0, 24, 1.0, True, 'css')
    centro = 2000.0 / (cl * 24)
    assert basso == pytest.approx(centro / 4, rel=1e-6)
    assert alto == pytest.approx(centro * 4, rel=1e-6)


def test_depurazione_extrarenale_toglie_il_controllo():
    from pigato_bayes import models
    assert models.pk_attesa('meropenem', 70.0, 55, rrt=True)[0] is None


def test_anuria_abbassa_la_clearance_attesa():
    """Con filtrato ridotto resta la sola quota non renale: il 30% per il meropenem."""
    from pigato_bayes import models
    piena = models.pk_attesa('meropenem', 70.0, 55)[0]
    anurica = models.pk_attesa('meropenem', 70.0, 55, egfr=0.01, egfr_atteso=100.0)[0]
    assert anurica == pytest.approx(piena * 0.30, rel=0.01)
    meta = models.pk_attesa('meropenem', 70.0, 55, egfr=50.0, egfr_atteso=100.0)[0]
    assert meta == pytest.approx(piena * 0.65, rel=0.01)


def test_farmaci_senza_atteso_dichiarato():
    """Voriconazolo (cinetica non lineare) e colistimetato (profarmaco) restano senza controllo."""
    from pigato_bayes import models
    for fid in ('voriconazole', 'colistin'):
        assert models.PK_ATTESA[fid]['cl'] is None
        assert models.PK_ATTESA[fid]['calcolo']
    assert models.pk_attesa('voriconazole', 70.0, 55)[0] is None


def test_nei_liquidi_la_quota_libera_al_sito_non_si_moltiplica_per_fu():
    """In liquor ed ELF il farmaco misurato è già libero: applicare di nuovo fu lo sottostima."""
    # ceftobiprolo, fu 0,84, ELF/plasma totale 0,25
    liq = rp._valuta('css', R['ceftobiprole'], {'conc': 20.0, 'tipo_livello': 'Css'}, 2.0, 0.25, 'lung',
                     1500, None, 'staphylococcus_aureus', 'ceftobiprole', 40.0, None, kp_fluido=True)
    assert liq['sito_libero'] and liq['sito_fluido']
    assert abs(liq['c_sito'] - 20.0 * 0.25) < 1e-9
    assert abs(liq['r_sito'] - 20.0 * 0.25 / 2.0) < 1e-9
    # la stessa voce trattata come omogenato: la quota libera al sito scende di 1/fu
    omo = rp._valuta('css', R['ceftobiprole'], {'conc': 20.0, 'tipo_livello': 'Css'}, 2.0, 0.25, 'lung',
                     1500, None, 'staphylococcus_aureus', 'ceftobiprole', 40.0, None)
    assert not omo.get('sito_libero')
    assert abs(omo['r_sito'] - liq['r_sito'] * 0.84) < 1e-9


def test_dove_la_regola_non_ha_fu_la_matrice_cambia_solo_l_etichetta():
    """Il cefepime ha il target sulla totale: lì la matrice non sposta nessun numero."""
    liq = rp._valuta('css', R['cefepime'], {'conc': 40.0, 'tipo_livello': 'Css'}, 2.0, 0.39, 'lung',
                     4000, None, 'enterobacterales', 'cefepime', 40.0, None, kp_fluido=True)
    omo = rp._valuta('css', R['cefepime'], {'conc': 40.0, 'tipo_livello': 'Css'}, 2.0, 0.39, 'lung',
                     4000, None, 'enterobacterales', 'cefepime', 40.0, None)
    assert abs(liq['r_sito'] - omo['r_sito']) < 1e-9 and liq['azione'] == omo['azione']
    assert liq['sito_libero'] and not omo.get('sito_libero')


def test_il_cefiderocolo_nel_polmone_non_chiede_piu_di_aumentare():
    """Con il Kp della fonte (0,34 su plasma libero) il rapporto al sito supera il target."""
    reg, kp_val = R['cefiderocol'], 0.34
    v = rp._valuta('css', reg, {'conc': 63.0, 'tipo_livello': 'Css'}, 2.0, kp_val, 'lung',
                   6000, None, 'enterobacterales', 'cefiderocol', 40.0, None, kp_libero=True)
    assert v['sito_libero'] and abs(v['r_sito'] - 63.0 * 0.42 * 0.34 / 2.0) < 1e-9
    assert v['azione'] == 'MANTIENI'
    # con il vecchio valore tipico 0,15 su base totale la proposta era un aumento del 50%
    vecchio = rp._valuta('css', reg, {'conc': 63.0, 'tipo_livello': 'Css'}, 2.0, 0.15, 'lung',
                         6000, None, 'enterobacterales', 'cefiderocol', 40.0, None)
    assert vecchio['azione'] == 'AUMENTA' and vecchio['pct'] == 50


def test_la_base_del_kp_vale_anche_fuori_dal_ramo_css():
    """Nei rami range, auc e fq la concentrazione al sito segue la base dichiarata."""
    # range: voriconazolo, Kp libero/libero 1,0 e fu 0,42
    r = rp._valuta('range', R['voriconazole'], {'conc': 4.0}, 0.5, 1.0, 'skin',
                   400, None, '—', 'voriconazole', 40.0, None, kp_libero=True, fu_pen=0.42)
    assert r['sito_libero'] and abs(r['c_sito'] - 4.0 * 0.42) < 1e-9
    # auc: vancomicina, Kp totale/totale da omogenato osseo, nessuna quota libera dichiarata
    a = rp._valuta('auc', R['vancomycin'], {'conc': 15.0, 'auc': 500.0}, 1.0, 0.41, 'bone',
                   2000, None, 'staphylococcus_aureus', 'vancomycin', 40.0, None, fu_pen=0.45)
    assert not a.get('sito_libero') and abs(a['c_sito'] - 15.0 * 0.41) < 1e-9
    # fq: levofloxacina nel liquor, matrice priva di proteine
    f = rp._valuta('fq', R['levofloxacin'], {'picco': 10.0}, 0.5, 0.71, 'cns',
                   500, None, '—', 'levofloxacin', 40.0, None, kp_fluido=True, fu_pen=0.69)
    assert f['sito_libero'] and f['sito_fluido'] and abs(f['c_sito'] - 10.0 * 0.71) < 1e-9


# ------------------------------------- età gestazionale e firma dei widget
def test_eta_gestazionale_entra_nella_clearance_attesa():
    """
    _plausibilita deve passare l'EG a renal.egfr_atteso_eta: senza, un pretermine viene
    trattato come nato a 40 settimane, l'eGFR atteso è sovrastimato e la clearance attesa
    sottostimata, quindi una concentrazione impossibilmente alta non viene più segnalata.
    """
    from pigato_bayes import renal
    gg, peso, altezza, sesso = 10, 1.1, 37.0, 'Maschio'
    atteso_pretermine = renal.egfr_atteso_eta(gg, 28.0, peso=peso, altezza=altezza, sesso=sesso)
    atteso_a_termine = renal.egfr_atteso_eta(gg, None, peso=peso, altezza=altezza, sesso=sesso)
    assert atteso_pretermine < atteso_a_termine * 0.5      # 14,0 contro 35,6 mL/min/1,73 m²

    eg = {'valore': 13.6, 'formula': 'test'}
    lv = {'conc': 200.0}
    arg = dict(fid='meropenem', dose_die=100.0, tau=8.0, tinf=0.5, peso=peso,
               eta=gg / 365.25, altezza=altezza, sesso=sesso, eg=eg, rrt=False,
               continua=False, unita_dose='mg')
    _, riga_pretermine = rp._plausibilita(lv, eg_sett=28.0, **arg)
    _, riga_a_termine = rp._plausibilita(lv, eg_sett=None, **arg)
    assert riga_pretermine != riga_a_termine
    # con l'EG la clearance attesa è più alta, quindi la valle attesa più bassa
    assert float(riga_pretermine.split("L/h")[0].split()[-1].replace(',', '.')) > \
           float(riga_a_termine.split("L/h")[0].split()[-1].replace(',', '.'))


def test_firma_dei_widget_cambia_con_intervallo_e_funzione_renale():
    """
    La firma entra nelle chiavi dei widget di azione, dose, regime e commento: deve cambiare
    con ogni dato da cui quei default sono calcolati. Prima comprendeva solo azione, pct e
    nuova dose, quindi un cambio di intervallo o di testo renale lasciava in pagina il regime
    e il commento calcolati sui valori precedenti.
    """
    #    val,                          nuova_dose, mic, kp, sede, conc, dose_die, modalita,
    #    tau, tau_n, unita_dose, rene_txt, fid
    base = [{'azione': 'MANTIENI', 'pct': 0}, None, 1.0, None, 'sistemico', 12.0, 3000.0,
            'Intermittente', 8.0, 6.0, 'mg', "funzione renale conservata", 'meropenem']
    f0 = rp._firma_widget(*base)
    assert rp._firma_widget(*base) == f0                     # stabile a parità di dati

    def cambiando(i, v):
        d = list(base)
        d[i] = v
        return rp._firma_widget(*d)

    assert cambiando(8, 12.0) != f0                          # intervallo
    assert cambiando(9, 4.0) != f0                           # intervallo accorciato
    assert cambiando(10, 'MUI') != f0                        # unità di dose
    assert cambiando(11, "insufficienza renale") != f0       # testo renale
    assert cambiando(12, 'meropenem_ev') != f0               # farmaco
    # l'albumina e la concentrazione libera arrivano dentro la valutazione
    assert cambiando(0, {'azione': 'MANTIENI', 'pct': 0, 'albumina': 27.0}) != f0
    assert cambiando(0, {'azione': 'MANTIENI', 'pct': 0, 'c_libera': 1.8}) != f0


def test_albumina_obbligatoria_per_il_ceftriaxone_nel_referto():
    """
    Senza albumina il referto del ceftriaxone non arriva alla valutazione (scelta di Marcello del
    30/12/2026): fra 2,7 e 4,5 g/dL la concentrazione libera, e con essa la dose, cambia di 1,6
    volte, quindi un valore assunto deciderebbe la proposta. Per la cefazolina resta facoltativa.
    """
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('ceftriaxone', [('20/11/2026', 5.0)], str(RADICE)),
                               default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST01")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in BAMBINO.items():
        assert _imposta(at, k, v), k
    assert _imposta(at, "Dose giornaliera (mg/die)", 2000.0)
    _imposta(at, "MIC (mg/L)", 0.5)
    _sblocca(at)
    assert not at.exception, [e.value for e in at.exception]
    assert any("Albumina obbligatoria" in w.value for w in at.warning)
    assert not [c.value for c in at.code]
    # il campo è dichiarato obbligatorio nell'etichetta
    assert [w for w in at.number_input if w.label == "Albumina (g/dL)"]
    # inserendola, il referto compare
    assert _imposta(at, "Albumina (g/dL)", 3.0)
    _sblocca(at)
    assert [c.value for c in at.code]


def test_albumina_resta_facoltativa_per_la_cefazolina():
    """Il legame della cefazolina non cambia: albumina facoltativa e valore assunto dichiarato."""
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_function(_harness, args=('cefazolin', [('20/11/2026', 40.0)], str(RADICE)),
                               default_timeout=60)
    at.run()
    at.text_input(key='r_codice').input("TEST01")
    at.run()
    at.selectbox(key='r_sesso').set_value("Maschio")
    at.run()
    for k, v in BAMBINO.items():
        assert _imposta(at, k, v), k
    assert _imposta(at, "Dose giornaliera (mg/die)", 6000.0)
    _imposta(at, "MIC (mg/L)", 1.0)
    _sblocca(at)
    assert not at.exception, [e.value for e in at.exception]
    assert [w for w in at.number_input if w.label == "Albumina (g/dL, facoltativa)"]
    testo = [c.value for c in at.code]
    assert testo and "assunta l'albumina di riferimento del modello" in testo[0]


def test_clearance_renale_aumentata_fra_le_cause_del_livello_basso():
    """
    Il fattore renale di models.pk_attesa è limitato a 1, quindi un filtrato sopra l'atteso non
    alza la clearance attesa: con una quota renale alta una valle davvero bassa finisce fuori
    dall'intervallo possibile. L'avviso deve citare la clearance renale aumentata accanto
    all'errore di prelievo o di laboratorio.
    """
    # infusione continua: è lì che il limite inferiore è davvero raggiungibile, perché con un
    # beta-lattamico a emivita corta e dose intermittente la valle attesa può scendere a zero
    paz = dict(fid='cefepime', dose_die=4000.0, tau=24.0, tinf=24.0, peso=26.0, eta=8.0,
               altezza=128.0, sesso='Maschio', rrt=False, continua=True, unita_dose='mg')
    # eGFR 220 contro i 94 mL/min/1,73 m² attesi per l'età: ARC conclamata
    arc, _ = rp._plausibilita({'conc': 2.0}, eg={'valore': 220.0}, **paz)
    assert arc and "clearance renale aumentata" in arc[0]
    assert "Quota renale 85%" in arc[0]
    # con un filtrato normale la frase non compare
    normale, _ = rp._plausibilita({'conc': 2.0}, eg={'valore': 100.0}, **paz)
    assert normale and "clearance renale aumentata" not in normale[0]
    # e nemmeno quando il livello è alto, non basso
    alto, _ = rp._plausibilita({'conc': 400.0}, eg={'valore': 220.0}, **paz)
    assert alto and "clearance renale aumentata" not in alto[0]


def test_maturazione_renale_non_applicata_dichiarata_nel_lattante():
    """
    Senza creatinina, o senza i dati per l'eGFR atteso, il fattore renale non entra in
    pk_attesa e la clearance resta quella dell'adulto scalata sul peso: sotto l'anno è la
    correzione che pesa di più, e va dichiarato.
    """
    paz = dict(fid='cefepime', dose_die=300.0, tau=12.0, tinf=0.5, peso=5.0, altezza=60.0,
               sesso='Maschio', rrt=False, continua=False, unita_dose='mg')
    senza_rene, _ = rp._plausibilita({'conc': 900.0}, eta=0.3, eg=None, **paz)
    assert any("non corretta per la maturazione renale" in a for a in senza_rene)
    # con il filtrato la correzione c'è e la dichiarazione non serve
    con_rene, _ = rp._plausibilita({'conc': 900.0}, eta=0.3, eg={'valore': 40.0}, **paz)
    assert not any("non corretta per la maturazione renale" in a for a in con_rene)
    # oltre l'anno di vita la dichiarazione non compare
    bambino, _ = rp._plausibilita({'conc': 900.0}, eta=8.0, eg=None,
                                  **{**paz, 'peso': 26.0, 'altezza': 128.0})
    assert not any("non corretta per la maturazione renale" in a for a in bambino)


def test_ogni_farmaco_ha_una_bibliografia():
    agenti = {a['id']: a for a in json.loads((RADICE / 'pigato_bayes/data/tdm_targets.json').read_text())['agents']}
    senza = [f for f, a in agenti.items() if not rules.bibliografia(f, R.get(f, {'tipo': 'info'})['tipo'], a)]
    assert not senza


def test_le_fonti_nominate_nelle_regole_sono_nella_bibliografia_del_farmaco():
    """Un 'Autore anno' scritto nel testo di una regola compare fra le voci che il referto stampa."""
    import re
    agenti = {a['id']: a for a in json.loads((RADICE / 'pigato_bayes/data/tdm_targets.json').read_text())['agents']}

    def testi(o):
        if isinstance(o, str):
            yield o
        elif isinstance(o, dict):
            for v in o.values():
                yield from testi(v)
        elif isinstance(o, (list, tuple)):
            for v in o:
                yield from testi(v)

    mancanti = []
    for fid, r_ in R.items():
        voci = rules.bibliografia(fid, r_['tipo'], agenti[fid])
        for t in testi(r_):
            for nome, anno in re.findall(r"([A-Z][a-zà-ü]+(?: [A-Z][a-z]+)?)(?: & [A-Z][a-z]+)? ((?:19|20)\d\d)\b", t):
                if not any(v.startswith(nome) and f" {anno};" in v for v in voci):
                    mancanti.append((fid, nome, anno))
    assert not mancanti, mancanti

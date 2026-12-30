"""
Modulo TDM bayesiana: daptomicina, ciprofloxacina, ceftriaxone, dalbavancina, aminoglicosidi.

Flusso: scelta della molecola (vincolante per la sessione) → dati biometrici →
dosi e livelli → MAP bayesiano → risultati, proposta, referto → registrazione
esplicita nello storico (JSON per paziente × molecola).
"""

from datetime import datetime, timedelta

import hashlib
import math
import json
import numpy as np
import pandas as pd
import streamlit as st

from . import charts, models, renal, rules, storage, ui
from .pk_engine import (conc, emivite, incompatibilita, mappa_bayesiana, metriche_finestra, tempo_sotto_soglia,
                        volume_stazionario)

MODULO = 'bayes'
P = 'b'   # prefisso delle chiavi dei widget

FARMACI = {
    'Daptomicina': "Lipopeptide · Soraluce, Wei/Bradley, Ye, Lim",
    'Ciprofloxacina': "Fluorochinolone · Hirt, Rajagopalan, Forrest",
    'Ceftriaxone': "Cefalosporina · Hartman",
    'Dalbavancina': "Lipoglicopeptide · Mariani, Cojutti, Baiardi",
    'Gentamicina': "Aminoglicoside · Llanos-Paez",
    'Amikacina': "Aminoglicoside · Alhadab, Llanos-Paez",
    'Tobramicina': "Aminoglicoside · Llanos-Paez, Hennig",
}
AMINO = ('Gentamicina', 'Amikacina', 'Tobramicina')
PER_RIGA = 4   # molecole per riga nella pagina di scelta

WIDGETS = ['eta_unita', 'eta_val', 'peso', 'altezza', 'crea', 'alb', 'cys', 'muscolo', 'steroidi', 'eg', 'mic', 'crrt', 'sc', 'qef',
           'dialisi', 'modello', 'fibrosi', 'editor_dosi', 'editor_livelli', 'codice', 'sesso']


def _k(nome):
    return f"{P}_{nome}"


def _pulisci_widget():
    for w in WIDGETS:
        st.session_state.pop(_k(w), None)
    for k in list(st.session_state.keys()):
        if k.startswith(f"{P}_fc_") or k.startswith(f"{P}_am_"):
            st.session_state.pop(k, None)


def _widget_da_json(dati):
    _pulisci_widget()
    st.session_state[_k('codice')] = dati.get('codice_paziente', '') or ''
    st.session_state[_k('sesso')] = dati.get('sesso') or None
    ult = dati['monitoraggi'][-1] if dati.get('monitoraggi') else None
    if not ult:
        return
    if ult.get('eta_giorni') is not None:
        st.session_state[_k('eta_unita')] = 'Anni'
        st.session_state[_k('eta_val')] = round(ult['eta_giorni'] / 365.25, 2)
    for campo, w in (('peso', 'peso'), ('altezza', 'altezza'), ('creatinina', 'crea'), ('mic', 'mic'),
                     ('eg_sett', 'eg'), ('cistatina', 'cys'), ('albumina', 'alb')):
        if ult.get(campo) is not None:
            st.session_state[_k(w)] = float(ult[campo])
    for campo, w in (('muscolo_ridotto', 'muscolo'), ('glucocorticoidi', 'steroidi'),
                     ('fibrosi_cistica', 'fibrosi')):
        st.session_state[_k(w)] = bool(ult.get(campo))
    validi = set(models.DALBA_MODELLI) | set(models.CIPRO_MODELLI) | {m for v in models.AMINO_MODELLI.values() for m in v}
    mod = ult.get('modello_scelto') or ult.get('modello_dalba')   # 'modello_dalba': file v6.0
    if mod in validi:
        st.session_state[_k('modello')] = mod


def _parse_dt(d, o):
    d, o = str(d).strip(), str(o).strip()
    if not d or not o or d.lower() in ('nan', 'none') or o.lower() in ('nan', 'none'):
        return None
    for fmt in ("%d/%m/%Y", "%Y-%m-%d"):
        try:
            dd = datetime.strptime(d, fmt).date()
            break
        except ValueError:
            dd = None
    if dd is None:
        return None
    try:
        tt = datetime.strptime(o[:5], "%H:%M").time()
    except ValueError:
        return None
    return datetime.combine(dd, tt)


def _tabella(righe, numeriche):
    """DataFrame per st.data_editor: colonne numeriche come float (celle vuote = NaN,
    non la scritta 'None'), testo come stringa."""
    df = pd.DataFrame(righe)
    for c in df.columns:
        if c in numeriche:
            df[c] = pd.to_numeric(df[c], errors='coerce').astype(float)
        else:
            df[c] = df[c].fillna("").astype(str)
    return df


def _num(v):
    try:
        f = float(v)
        return None if np.isnan(f) else f
    except (TypeError, ValueError):
        return None


# ------------------------------------------------------------------

def _scelta_molecola():
    ui.passo("Passo 1")
    st.markdown("### Molecola")
    st.caption("Storico JSON caricabile dopo la scelta della molecola. "
               "Il cambio di molecola elimina i dati non scaricati.")
    nomi = list(FARMACI)
    for i in range(0, len(nomi), PER_RIGA):
        cols = st.columns(PER_RIGA, vertical_alignment="bottom")
        for col, f in zip(cols, nomi[i:i + PER_RIGA]):
            with col, st.container(border=True):
                st.markdown(f"**{f}**")
                st.caption(FARMACI[f])
                if st.button(f"Seleziona {f.lower()}", key=f"{P}_sel_{f}", width="stretch",
                             type="primary"):
                    st.session_state[_k('farmaco')] = f
                    storage.reset(MODULO, f)
                    _pulisci_widget()
                    st.session_state.pop(_k('risultati'), None)
                    st.rerun()


def render():
    ui.intestazione("TDM bayesiana")
    st.caption(ui.AVVISO)
    farmaco = st.session_state.get(_k('farmaco'))
    if farmaco is None:
        _scelta_molecola()
        return

    sto, codice, sesso, sintesi, cambia, nuovo = storage.barra(MODULO, farmaco, P, "molecola", _widget_da_json)

    def _cambia():
        _pulisci_widget()
        st.session_state.pop(_k('farmaco'), None)
        st.session_state.pop(_k('risultati'), None)
        storage.reset(MODULO)

    ui.conferma("cambia", "Cambiare molecola?", ui.messaggio_perdita(
            storage.get(MODULO), f"Azzeramento del paziente in corso ({farmaco}) e ritorno alla selezione "
                                 "della molecola."),
               _cambia, cambia)

    def _nuovo():
        _pulisci_widget()
        storage.reset(MODULO, farmaco)
        st.session_state.pop(_k('risultati'), None)
        st.session_state.pop(f'{P}_ultimo_file', None)
        st.session_state.pop(f'{P}_msg', None)

    ui.conferma("nuovo", "Iniziare un nuovo paziente?", ui.messaggio_perdita(
            sto, f"Azzeramento dei dati del paziente '{codice or 'senza codice'}'. Molecola invariata: "
                 f"{farmaco}."),
               _nuovo, nuovo)
    if not codice or not sesso:
        st.warning("Codice paziente e sesso biologico obbligatori.")
        return

    ult = sto['monitoraggi'][-1] if sto.get('monitoraggi') else None

    # ---------------- Passo 2 ----------------
    ui.passo("Passo 2")
    st.markdown("### Dati biometrici e clinici")
    with st.container(border=True):
        a, b, c = st.columns(3, vertical_alignment="bottom")
        unita = a.selectbox("Unità età", ["Anni", "Mesi", "Giorni"], key=_k('eta_unita'))
        maxu = {"Anni": 100.0, "Mesi": 1200.0, "Giorni": 36500.0}[unita]
        eta_val = b.number_input(f"Età ({unita.lower()})", 0.0, maxu, value=None, key=_k('eta_val'))
        peso = c.number_input("Peso (kg)", 0.3, 300.0, value=None, format="%.1f", key=_k('peso'))
        gg = None
        if eta_val is not None:
            gg = int(round(eta_val * {"Anni": 365.25, "Mesi": 30.44, "Giorni": 1}[unita]))
        eta = gg / 365.25 if gg is not None else None
        a, b, c = st.columns(3, vertical_alignment="bottom")
        altezza = a.number_input("Altezza (cm)", 25.0, 250.0, value=None, format="%.0f", key=_k('altezza'),
                                 help="Lunghezza nel lattante.")
        crea = b.number_input("Creatinina (mg/dL)", 0.05, 25.0, value=None, step=0.01, format="%.2f",
                              key=_k('crea'))
        if farmaco == 'Dalbavancina':
            mic = c.number_input("MIC di riferimento (mg/L)", 0.001, 4.0, value=None, step=0.001,
                                 format="%.4f", key=_k('mic'))
        else:
            mic = c.number_input("MIC (mg/L)", 0.001, 64.0, value=None, step=0.001,
                                 format="%.4f", key=_k('mic'))

        alb = None
        if farmaco == 'Ceftriaxone':
            alb = st.number_input("Albumina (g/dL)", 0.5, 6.0, value=None, step=0.1, format="%.1f",
                                  key=_k('alb'),
                                  help="Obbligatoria per il calcolo della valle libera. Legame proteico "
                                       "saturabile: la frazione libera aumenta al ridursi dell'albumina. "
                                       "Nessun valore assunto: fra 2,7 e 4,5 g/dL la dose proposta varia di "
                                       "circa una volta e mezza.")

        a, b, c = st.columns(3, vertical_alignment="bottom")
        eg_sett = None
        if eta is not None and eta < 2:
            eg_sett = a.number_input("EG alla nascita (sett.)", 22.0, 42.0, value=None, key=_k('eg'),
                                     help="Per età postmestruale (aminoglicosidi) e formula del pretermine. "
                                          "Campo vuoto: 40 settimane.")
        dialisi = "Nessuna"
        if farmaco == 'Daptomicina' and gg is not None and gg < 6570:
            opz = list(models.IRC_OPZIONI)
            if 4380 <= gg < 6570:
                opz += ["Emodialisi (HD)", "Dialisi Peritoneale (CCPD)"]
            dialisi = b.selectbox("Funzione renale / dialisi", opz, key=_k('dialisi'),
                                  help="Correzione Ye 2022 per fascia di IRC.")
        crrt = c.checkbox("CRRT", key=_k('crrt'), help="Terapia sostitutiva renale continua.")
        Sc, Qef = 0.2, 2.0
        if crrt:
            a, b = st.columns(2, vertical_alignment="bottom")
            Sc = a.number_input("Sieving coefficient", 0.01, 1.0, 0.2 if farmaco not in AMINO else 0.85, 0.01,
                                key=_k('sc'))
            Qef = b.number_input("Flusso effluente (L/h)", 0.1, 6.0, 2.0, 0.1, key=_k('qef'))
        cys, musc, ster = ui.campi_cistatina(_k)
        fibrosi = False
        if farmaco in AMINO:
            fibrosi = st.checkbox("Fibrosi cistica", key=_k('fibrosi'),
                                  help="Tetti di dose in fibrosi cistica: tobramicina 10 mg/kg (max 600 mg "
                                       "per dose), amikacina 40 mg/kg.")
        modello = None
        if farmaco == 'Dalbavancina':
            modello = st.selectbox("Modello PK", list(models.DALBA_MODELLI), key=_k('modello'))
        elif farmaco in AMINO:
            modello = st.selectbox("Modello PK", models.AMINO_MODELLI[farmaco], key=_k('modello'))
        elif farmaco == 'Ciprofloxacina':
            idx = 2 if (eta is not None and eta >= 18) else 0
            modello = st.selectbox("Modello PK", models.CIPRO_MODELLI, index=idx, key=_k('modello'),
                                   help="Hirt 2021: covariate eGFR ed età. Rajagopalan 2003: CL più alte "
                                        "(~0,7 vs ~0,45 L/h/kg a 8 anni). La stima MAP corregge la differenza "
                                        "in base ai livelli.")

    eg = None
    if eta is not None and crea:
        eg = renal.egfr_scelta(eta, sesso, peso, altezza, crea, eg_sett, cys, musc, ster)
        with st.container(border=True):
            st.markdown("**Funzione renale stimata**")
            st.caption(eg['nota'])
            ui.schede(ui.schede_egfr(eg))
            ui.avvisi_renali(eg)
    ui.sintesi(sintesi, eta, peso, eg)
    crea_mod = eg['crea_modelli'] if eg else crea

    mancano = [n for n, v in (("età", gg), ("peso", peso), ("MIC", mic)) if v is None]
    if farmaco != 'Dalbavancina' and crea is None:
        mancano.append("creatinina")
    if farmaco in AMINO and modello and modello.startswith('Llanos') and not altezza:
        mancano.append("altezza (massa magra)")
    if farmaco == 'Ciprofloxacina' and modello and modello.startswith('Forrest') and not altezza:
        mancano.append("altezza (BSA)")
    if farmaco == 'Ceftriaxone' and not altezza:
        mancano.append("altezza (eGFR di Schwartz 2012, la formula del modello)")
    if mancano:
        st.warning("Campi da compilare: " + ", ".join(mancano) + ".")

    # ---------------- Passo 3 ----------------
    ui.passo("Passo 3")
    st.markdown("### Somministrazioni e livelli")
    t_inf_def = 0.5 if farmaco not in ('Ciprofloxacina',) else 1.0
    if farmaco in AMINO:
        st.caption("Aminoglicosidi: data e ora reali del prelievo (es. 10 h dall'inizio dell'infusione). "
                   "Sufficiente un solo livello: la stima aggiorna soprattutto la clearance, il volume resta "
                   "vicino al prior.")
    t0 = datetime.now()
    t_ult_storico = -1
    dosi_rows, liv_rows = [], []
    if ult and ult.get('storia_dosi'):
        t0 = datetime.strptime(ult['data_prima_dose'], '%Y-%m-%d %H:%M')
        for s in ult['storia_dosi']:
            dt = t0 + timedelta(hours=s['ore'])
            dosi_rows.append({"Data": dt.strftime("%d/%m/%Y"), "Ora": dt.strftime("%H:%M"),
                              "Dose (mg)": s['dose'], "Inf. (h)": s.get('tinf', t_inf_def)})
        t_ult_storico = ult['storia_dosi'][-1]['ore']
        for l in ult.get('livelli', []):
            dt = t0 + timedelta(hours=l['ore'])
            liv_rows.append({"Data": dt.strftime("%d/%m/%Y"), "Ora": dt.strftime("%H:%M"),
                             "mg/L": l['conc'], "Nota": l.get('nota', '')})
    else:
        dosi_rows.append({"Data": "", "Ora": "", "Dose (mg)": None, "Inf. (h)": t_inf_def})
    liv_rows.append({"Data": "", "Ora": "", "mg/L": None, "Nota": ""})

    ca, cb = st.columns(2, vertical_alignment="bottom")
    with ca:
        st.markdown("**Somministrazioni**")
        df_d = st.data_editor(_tabella(dosi_rows, ["Dose (mg)", "Inf. (h)"]), num_rows="dynamic", width="stretch",
                              height=280, key=_k('editor_dosi'),
                              column_config={"Dose (mg)": st.column_config.NumberColumn(format="%.1f", min_value=0.1),
                                             "Inf. (h)": st.column_config.NumberColumn(format="%.2f", min_value=0.05,
                                                                                            max_value=24.0)})
    with cb:
        st.markdown("**Livelli plasmatici**")
        df_l = st.data_editor(_tabella(liv_rows, ["mg/L"]), num_rows="dynamic", width="stretch",
                              height=280, key=_k('editor_livelli'),
                              column_config={"mg/L": st.column_config.NumberColumn(format="%.3f", min_value=0.0)})
    st.caption("Data GG/MM/AAAA, ora HH:MM. Righe registrate modificabili solo per errori di trascrizione.")

    storia, livelli, scartate = [], [], []
    for i, (_, r) in enumerate(df_d.iterrows(), start=1):
        dt = _parse_dt(r.get("Data"), r.get("Ora"))
        dose = _num(r.get("Dose (mg)"))
        tinf = _num(r.get("Inf. (h)")) or t_inf_def
        if dt and dose:
            storia.append({'dt': dt, 'dose': dose, 'tinf': tinf})
        elif dose or str(r.get("Data") or "").strip() or str(r.get("Ora") or "").strip():
            scartate.append(f"somministrazione {i}")
    for i, (_, r) in enumerate(df_l.iterrows(), start=1):
        dt = _parse_dt(r.get("Data"), r.get("Ora"))
        cc = _num(r.get("mg/L"))
        if dt and cc is not None:
            livelli.append({'dt': dt, 'conc': cc, 'nota': str(r.get("Nota") or "")})
        elif cc is not None or str(r.get("Data") or "").strip() or str(r.get("Ora") or "").strip():
            scartate.append(f"livello {i}")
    if scartate:
        st.warning("Righe incomplete o con data/ora non leggibile, escluse dal calcolo: " + ", ".join(scartate)
                   + ". Formato atteso GG/MM/AAAA e HH:MM.")
    firma_input = hashlib.md5(json.dumps(
        [sesso, gg, peso, altezza, crea, cys, musc, ster, eg_sett, mic, crrt, Sc, Qef, dialisi, modello, fibrosi,
         [(str(x['dt']), x['dose'], x['tinf']) for x in storia], [(str(x['dt']), x['conc']) for x in livelli]],
        default=str).encode()).hexdigest()

    if st.button("Avvia il calcolo bayesiano", type="primary", width="stretch", key=f"{P}_calcola"):
        if mancano:
            st.error("Compila prima: " + ", ".join(mancano) + ".")
        elif not storia:
            st.error("Nessuna somministrazione valida in tabella.")
        elif not livelli:
            st.error("Almeno un livello plasmatico obbligatorio.")
        elif any(l['conc'] <= 0 for l in livelli):
            st.error("Livello pari a 0 mg/L: la stima bayesiana richiede concentrazioni maggiori di zero e il "
                     "modello non gestisce i valori sotto il limite di quantificazione. Eliminare la riga o "
                     "riportare il valore misurato.")
        else:
            _calcola(farmaco, codice, sesso, gg, eta, peso, altezza, crea_mod, eg_sett, eg, mic, crrt, Sc, Qef,
                     dialisi, modello, storia, livelli, t_ult_storico, alb, fibrosi)
            if st.session_state.get(_k('risultati')):
                st.session_state[_k('risultati')]['firma_input'] = firma_input

    R = st.session_state.get(_k('risultati'))
    if R and R['farmaco'] == farmaco and R['codice'] == codice:
        if R.get('firma_input') not in (None, firma_input):
            st.warning("Dati modificati dopo l'ultimo calcolo: risultati non aggiornati. Ripetere il calcolo "
                       "bayesiano.")
        else:
            _mostra_risultati(R, sto)

    with st.expander(f"Storico di sessione — {farmaco}"):
        mon = sto.get('monitoraggi', [])
        if not mon:
            st.info("Nessuna valutazione registrata.")
        else:
            df = pd.DataFrame(mon)
            cols = [c for c in ['data_val', 'creatinina', 'egfr_valore', 'mic', 'dose_mg', 'n_dosi',
                                'n_livelli', 'CL_ind', 'AUC24'] if c in df.columns]
            st.dataframe(df[cols], width="stretch")
            sel = st.selectbox("Rimuovi un record errato", ["—"] + [f"#{i} — {r.get('data_val')}" for i, r in enumerate(mon)],
                               key=f"{P}_rimuovi_sel")
            if sel != "—" and st.button("Rimuovi record", key=f"{P}_rimuovi"):
                mon.pop(int(sel.split('#')[1].split(' ')[0]))
                st.rerun()

    with st.expander("Modelli e verifica delle fonti"):
        st.code(models.VERIFICA.strip(), language='text', wrap_lines=True)


def _prior(farmaco, sesso, gg, peso, altezza, crea, eg_sett, eg, crrt, Sc, Qef, dialisi, modello):
    egv = eg['valore'] if eg else None
    if farmaco == 'Daptomicina':
        return models.prior_dapto(sesso, gg, peso, crea, crrt, Sc, Qef, dialisi, egfr=egv, altezza=altezza,
                                  eg_sett=eg_sett)
    if farmaco == 'Ciprofloxacina':
        return models.prior_cipro(sesso, gg, peso, crea, crrt, Sc, Qef, altezza=altezza, egfr=egv, modello=modello)
    if farmaco == 'Ceftriaxone':
        return models.prior_ceftriaxone(sesso, gg, peso, altezza, crea, crrt, Sc, Qef, egfr=egv)
    if farmaco == 'Dalbavancina':
        return models.prior_dalba(peso, modello)
    return models.prior_amino(farmaco, modello, sesso, gg, peso, altezza, crea, crrt, Sc, Qef, eg_sett=eg_sett)


NOMI_PARAMETRI = {'CL': "clearance", 'V1': "volume centrale", 'Q': "clearance intercompartimentale",
                  'V2': "volume periferico", 'Q3': "clearance verso il compartimento profondo",
                  'V3': "volume profondo"}
# Due avvisi, nessuno dei due ferma la proposta (scelta di Marcello del 30/12/2026).
AVVISO_LIVELLI = ("Proposta da valutare con cautela: un valore è fuori dalla popolazione del modello. "
                  "Controllare orari, dosi, sede del prelievo e valore del laboratorio prima di procedere")


def _avvisi_incompatibilita(pr, par, storia, livelli, t0):
    """Frasi per pagina e referto quando i livelli non sono compatibili con il modello; vuoto altrimenti."""
    arg = (pr['sigma_prop'], pr['sigma_add'], pr['t_inf'])
    err = pr.get('errore', 'log')
    parametri, residui = incompatibilita(pr['par'], pr['omega'], par, storia, livelli, *arg, errore=err)
    if not parametri and not residui:
        return []

    def nome_livello(l):
        return f"{ui.n(l['conc'], 2)} mg/L del {(t0 + timedelta(hours=l['ore'])).strftime('%d/%m/%Y %H:%M')}"

    fatti = [f"{NOMI_PARAMETRI[x['nome']]} {ui.n(x['rapporto'], 2)} volte il valore di popolazione" for x in parametri]
    fatti += [f"livello di {nome_livello(livelli[x['i']])} non riprodotto dalla stima ({ui.n(x['previsto'], 2)} mg/L)"
              for x in residui]
    avvisi = ["Livelli incompatibili con il modello: " + "; ".join(fatti)
              + ". La stima non è attendibile: controllare orari, dosi, sede del prelievo e valore del laboratorio."]
    if len(livelli) > 1:
        # quale livello, tolto, riporta la stima dentro il modello
        sospetti = []
        for i, l in enumerate(livelli):
            altri = livelli[:i] + livelli[i + 1:]
            p2, _ = mappa_bayesiana(pr['par'], pr['omega'], storia, altri, *arg, errore=err)
            if not any(incompatibilita(pr['par'], pr['omega'], p2, storia, altri, *arg, errore=err)):
                sospetti.append(l)
        if len(sospetti) == 1:
            avvisi.append(f"Escludendo il livello di {nome_livello(sospetti[0])} la stima rientra nel modello: "
                          "primo valore da verificare.")
        elif sospetti:
            avvisi.append("Livelli in contrasto fra loro: la stima rientra nel modello escludendone uno, non "
                          "identificabile dai dati.")
    return avvisi


def _calcola(farmaco, codice, sesso, gg, eta, peso, altezza, crea, eg_sett, eg, mic, crrt, Sc, Qef,
             dialisi, modello, storia, livelli, t_ult_storico, alb=None, fibrosi_cistica=False):
    t0 = min(s['dt'] for s in storia)
    dt_val = max(l['dt'] for l in livelli).strftime('%Y-%m-%d %H:%M')
    for s in storia:
        s['ore'] = (s['dt'] - t0).total_seconds() / 3600
    for l in livelli:
        l['ore'] = (l['dt'] - t0).total_seconds() / 3600
    storia = sorted([{'ore': s['ore'], 'dose': float(s['dose']), 'tinf': float(s['tinf'])} for s in storia],
                    key=lambda x: x['ore'])
    livelli = sorted([{'ore': l['ore'], 'conc': float(l['conc']), 'nota': l['nota']} for l in livelli],
                     key=lambda x: x['ore'])
    if any(l['ore'] < 0 for l in livelli):
        st.error("Un livello precede la prima dose: controllare date e ore.")
        return
    try:
        pr = _prior(farmaco, sesso, gg, peso, altezza, crea, eg_sett, eg, crrt, Sc, Qef, dialisi, modello)
    except ValueError as exc:
        st.error(str(exc))
        return
    # Omega pubblicati, senza modifiche: con pochi livelli il prior trattiene già Q e V2
    # (stima MAP, Sheiner & Beal 1982). Un parametro fisso si dichiara con omega 0 nel modello.
    om = dict(pr['omega'])
    with st.spinner("Stima MAP in corso…"):
        try:
            par, descr, avvisi_map = mappa_bayesiana(pr['par'], om, storia, livelli, pr['sigma_prop'],
                                                     pr['sigma_add'], pr['t_inf'], con_avvisi=True,
                                                     errore=pr.get('errore', 'log'))
        except ValueError as exc:
            st.error(str(exc))
            return
    avvisi_map = avvisi_map + _avvisi_incompatibilita(pr, par, storia, livelli, t0)
    t_last = storia[-1]['ore']
    taus = np.diff([s['ore'] for s in storia])
    tau_med = float(np.median(taus)) if len(taus) else None
    # AUC24 nelle 24 h dopo l'ultima dose, proseguendo il regime in atto
    # (stessa dose, intervallo mediano): con intervalli < 24 h la finestra
    # deve contenere anche le dosi successive.
    proiez = list(storia)
    if tau_med and tau_med < 24:
        k = 1
        while t_last + k * tau_med < t_last + 24 - 1e-6:
            proiez.append({'ore': t_last + k * tau_med, 'dose': storia[-1]['dose'], 'tinf': storia[-1]['tinf']})
            k += 1
    if tau_med and tau_med > 24:
        # intervalli > 24 h (es. daptomicina ogni 48 h in dialisi): AUC media giornaliera
        # sull'intervallo e Cmin a fine intervallo, non le prime 24 h dopo la dose
        auc_tau, cmax24, cmin24 = metriche_finestra(par, storia, t_last, tau_med, pr['t_inf'])
        auc24 = auc_tau * 24.0 / tau_med
    else:
        auc24, cmax24, cmin24 = metriche_finestra(par, proiez, t_last, 24.0, pr['t_inf'])
        if len(proiez) == 1:
            # dose singola: la finestra parte prima dell'infusione (C = 0); la Cmin utile è a fine finestra
            cmin24 = float(conc(par, proiez, t_last + 24.0, pr['t_inf'])[0])
    vss = volume_stazionario(par)
    thalf = emivite(par)[-1]          # emivita terminale
    # a regime: si prosegue con l'ultima dose all'intervallo mediano finché l'accumulo è completo
    # (almeno 5 emivite) e si misura l'ultimo intervallo
    tau_ss = tau_med or 24.0
    n_ss = int(min(80, max(5, np.ceil(5 * thalf / tau_ss) + 1)))
    s_ss = list(storia) + [{'ore': t_last + i * tau_ss, 'dose': storia[-1]['dose'], 'tinf': storia[-1]['tinf']}
                           for i in range(1, n_ss + 1)]
    auc_tau_ss, cmax_ss, cmin_ss = metriche_finestra(par, s_ss, t_last + n_ss * tau_ss, tau_ss, pr['t_inf'])
    auc24_ss = auc_tau_ss * 24.0 / tau_ss
    st.session_state[_k('risultati')] = dict(
        farmaco=farmaco, codice=codice, sesso=sesso, gg=gg, eta=eta, peso=peso, altezza=altezza, crea=crea,
        eg_sett=eg_sett, egfr_valore=eg['valore'] if eg else None, egfr_formula=eg.get('etichetta') if eg else None,
        egfr_tutte=eg['tutte'] if eg else {}, mic=mic, crrt=crrt, Sc=Sc, Qef=Qef, dialisi=dialisi, modello=modello, alb=alb,
        storia=storia, livelli=livelli, t0=t0.strftime('%Y-%m-%d %H:%M'), dt_val=dt_val,
        t_ult_storico=t_ult_storico, prior=pr, par=par, descr=descr, avvisi_map=avvisi_map, auc24=auc24, cmax24=cmax24, cmin24=cmin24,
        vss=vss, thalf=thalf, tau_med=tau_med, auc24_ss=auc24_ss, cmax_ss=cmax_ss, cmin_ss=cmin_ss,
        fibrosi_cistica=bool(fibrosi_cistica),
        crea_misurata=(eg or {}).get('creatinina', crea), cistatina=(eg or {}).get('cistatina'),
        muscolo_ridotto=(eg or {}).get('muscolo_ridotto', False), glucocorticoidi=(eg or {}).get('glucocorticoidi', False),
        avvisi_renali=(eg or {}).get('avvisi', []), registrato=False)


# ------------------------------------------------------------------

def _mostra_risultati(R, sto):
    farmaco, pr, par = R['farmaco'], R['prior'], R['par']
    storia, livelli, mic = R['storia'], R['livelli'], R['mic']
    t0 = datetime.strptime(R['t0'], '%Y-%m-%d %H:%M')
    st.markdown("---")
    ui.passo("Risultati")
    for avviso in R.get('avvisi_map', []):
        st.error(avviso)
    if pr['fuori_range']:
        st.warning("Paziente fuori dalla popolazione del modello: stima da interpretare con cautela.")
    sinistra, destra = st.columns([13, 7], gap="medium")
    with destra:
        _parametri(R)
        posto_referto = st.container()
        if pr['note']:
            st.markdown("#### Note del modello")
            ui.note(pr['note'])
    cima = sinistra.container()     # la proposta va qui, sopra il grafico che la giustifica
    # Il grafico sta qui, ma si disegna dopo il pannello: soglie e regime proposto li decide il
    # pannello, e con un avviso non ancora spuntato la proposta non si vede nemmeno in curva.
    posto_grafico = sinistra.container()
    grafico = {'soglie': [], 'fascia': None, 'proposta': None}
    blocco = ""
    with sinistra:
        if farmaco == 'Daptomicina':
            blocco = _pannello_dapto(R, cima, grafico)
        elif farmaco == 'Ciprofloxacina':
            blocco = _pannello_cipro(R, cima, grafico)
        elif farmaco == 'Ceftriaxone':
            blocco = _pannello_ceftriaxone(R, cima, grafico)
        elif farmaco == 'Dalbavancina':
            blocco = _pannello_dalba(R, t0, cima, grafico)
        else:
            blocco = _pannello_amino(R, t0, cima, grafico)
    with posto_grafico:
        _grafico(R, grafico)

    eg_txt = (f"{ui.n(R['egfr_valore'], 0)} mL/min/1,73 m² ({R['egfr_formula']})"
              if R.get('egfr_valore') else "N/D")
    tau_txt = f"{ui.n(R['tau_med'], 1)} h" if R['tau_med'] else "una sola dose"
    referto = (
        f"TDM BAYESIANA — {farmaco.upper()}\n"
        f"Data: {datetime.strptime(R['dt_val'], '%Y-%m-%d %H:%M'):%d/%m/%Y %H:%M} | Codice: {R['codice']} | Sesso: {R['sesso']} | Età: {ui.n(R['eta'], 1)} anni | "
        f"Peso: {ui.n(R['peso'], 1)} kg | Altezza: {ui.n(R['altezza'], 0)} cm\n\n"
        f"Modello: {pr['nome']}\n"
        + "".join(f"ATTENZIONE: {a}\n" for a in R.get('avvisi_map', []))
        + f"Creatinina: {ui.n(R.get('crea_misurata', R['crea']), 2)} mg/dL"
        + (f" | Cistatina C: {ui.n(R['cistatina'], 2)} mg/L" if R.get('cistatina') else "")
        + (" | massa muscolare ridotta" if R.get('muscolo_ridotto') else "")
        + (" | glucocorticoidi" if R.get('glucocorticoidi') else "")
        + (f" (ai modelli creatinina equivalente {ui.n(R['crea'], 2)} mg/dL)"
           if R.get('crea_misurata') and abs(R['crea'] - R['crea_misurata']) > 1e-6 else "")
        + f" | eGFR: {eg_txt}"
        + (f" | CRRT Sc {ui.n(R['Sc'], 2)}, Qef {ui.n(R['Qef'], 1)} L/h" if R['crrt'] else "") + "\n"
        f"Dosi: {len(storia)} (ultima {ui.n(storia[-1]['dose'], 0)} mg = {ui.n(storia[-1]['dose'] / R['peso'], 1)} mg/kg; "
        f"intervallo mediano {tau_txt}) | Livelli: {len(livelli)} | MIC: {ui.n(mic, 4)} mg/L\n\n"
        f"Parametri individuali (MAP): CL {ui.n(par['CL'], 3)} L/h; Vss {ui.n(R['vss'], 2)} L; "
        f"t½ {ui.n(R['thalf'], 1)} h\n"
        f"{blocco}"
    )
    if blocco == BLOCCATO:
        return
    with posto_referto:
        _mostra_referto(R, sto, referto)


def _mostra_referto(R, sto, referto):
    farmaco, pr, par = R['farmaco'], R['prior'], R['par']
    storia, livelli, mic = R['storia'], R['livelli'], R['mic']
    st.markdown("#### Referto")
    st.code(referto, language='text', wrap_lines=True)

    if R.get('registrato'):
        st.success("Valutazione registrata. Storico JSON da scaricare.")
    else:
        if st.button("Registra", type="primary", width="stretch",
                     key=f"{P}_registra", help="Riservato a occasioni cliniche reali."):
            rec = {
                'data_val': R['dt_val'], 'farmaco': farmaco, 'eta_giorni': R['gg'], 'peso': R['peso'],
                'altezza': R['altezza'], 'creatinina': R.get('crea_misurata', R['crea']), 'eg_sett': R['eg_sett'],
                'cistatina': R.get('cistatina'), 'albumina': R.get('alb'),
                'muscolo_ridotto': R.get('muscolo_ridotto', False),
                'glucocorticoidi': R.get('glucocorticoidi', False), 'fibrosi_cistica': R.get('fibrosi_cistica', False),
                'creatinina_modelli': R['crea'],
                'egfr_valore': R['egfr_valore'], 'egfr_formula': R['egfr_formula'], 'egfr_tutte': R['egfr_tutte'],
                'crrt': bool(R['crrt']), 'Sc': R['Sc'], 'Qef': R['Qef'], 'dialisi_tipo': R['dialisi'],
                'mic': mic, 'modello_scelto': R['modello'], 'modello': pr['nome'],
                'dose_mg': storia[-1]['dose'], 'tau_h': R['tau_med'], 'n_dosi': len(storia), 'n_livelli': len(livelli),
                'CL_ind': par['CL'], 'V1_ind': par['V1'], 'Q_ind': par.get('Q'), 'V2_ind': par.get('V2'),
                'Q3_ind': par.get('Q3'), 'V3_ind': par.get('V3'),
                'Vss': R['vss'], 'AUC24': R['auc24'], 'Cmin24': R['cmin24'],
                'AUC24_regime': R.get('auc24_ss'), 'Cmin_regime': R.get('cmin_ss'), 'Cmax_regime': R.get('cmax_ss'), 'referto': referto,
                'storia_dosi': storia, 'livelli': livelli, 'data_prima_dose': R['t0'],
            }
            sto['monitoraggi'].append(rec)
            R['registrato'] = True
            st.rerun()


def _auc24_regime(par, R):
    """AUC24 a regime con l'ultima dose all'intervallo in atto, come in `_calcola`."""
    ultima, tau, t_inf = R['storia'][-1], R['tau_med'] or 24.0, R['prior']['t_inf']
    n = int(min(80, max(5, np.ceil(5 * emivite(par)[-1] / tau) + 1)))
    s = list(R['storia']) + [{**ultima, 'ore': ultima['ore'] + i * tau} for i in range(1, n + 1)]
    return metriche_finestra(par, s, ultima['ore'] + n * tau, tau, t_inf)[0] * 24.0 / tau


def _parametri(R):
    """Tabella prior/MAP e modello usato."""
    pr, par = R['prior'], R['par']
    p0 = pr['par']
    st.markdown("#### Parametri individuali")
    ui.tabella_parametri([
        ("Clearance", "L/h", p0['CL'], par['CL'], 3),
        ("Volume (Vss)", "L", volume_stazionario(p0), R['vss'], 2),
        ("Emivita terminale", "h", emivite(p0)[-1], R['thalf'], 1),
        ("AUC24 a regime", "mg·h/L", _auc24_regime(p0, R), R.get('auc24_ss'), 0),
        ("AUC24 dosi già somministrate", "mg·h/L", None, R['auc24'], 0),
    ])
    st.caption(f"Modello: {pr['nome']}")
    st.caption(R['descr'])


def _grafico(R, g):
    """Profilo delle concentrazioni con i comandi di scala, soglie e proposta."""
    with st.container(horizontal=True, horizontal_alignment="right", gap="medium"):
        log = st.toggle("Scala log", key=f"{P}_gr_log")
        soglie = st.toggle("Soglie", value=True, key=f"{P}_gr_soglie",
                           disabled=not (g['soglie'] or g['fascia']))
        proposta = st.toggle("Proposta", value=True, key=f"{P}_gr_proposta", disabled=not g['proposta'])
    fig = charts.profilo(R['farmaco'], R['storia'], R['livelli'], R['par'], R['prior']['par'], R['prior']['t_inf'],
                         R['t_ult_storico'], g['soglie'] if soglie else None, log=log,
                         fascia=g['fascia'] if soglie else None, proposta=g['proposta'] if proposta else None,
                         tau_att=g.get('tau_att') or R['tau_med'] or 24.0)
    st.plotly_chart(fig, width="stretch", theme=None, key=f"{P}_gr_profilo")


def _curva_proposta(R, dose, tau, inizio=None):
    return {'dose': dose, 'tau': tau, 'inizio': R['storia'][-1]['ore'] + tau if inizio is None else inizio,
            'testo': f"{ui.n(dose, 0)} mg ogni {ui.n(tau, 0)} h"}


def _fibrosi(R):
    """Fibrosi cistica dichiarata: scegliere il modello di Hennig, che è della FC, vale come spuntarla."""
    return bool(R.get('fibrosi_cistica', False)) or str(R.get('modello') or '').startswith('Hennig')


def _tetto(R, tau=24.0):
    """Dose massima proponibile (mg per somministrazione) e riga da scrivere nel referto."""
    mg, fonte = models.tetto_dose(R['farmaco'], R['gg'], R['peso'], tau, _fibrosi(R))
    if mg is None:
        return None, ""
    riga = (f"Tetto di dose: {ui.n(mg, 0)} mg per somministrazione"
            + (f" ({ui.n(mg / R['peso'], 1)} mg/kg)" if R['peso'] else "") + f" — {fonte}")
    return mg, riga


BLOCCATO = "__bloccato__"


def _conferma(R, avvisi, chiave, dove=None):
    """
    Casella di spunta per ciascun avviso attivo: finché non è spuntata, proposta e referto non si
    vedono (scelta di Marcello del 30/12/2026). La chiave del widget contiene la firma dei dati e
    il testo dell'avviso, così un dato nuovo azzera la spunta.
    """
    avvisi = [a for a in avvisi if a]
    if not avvisi:
        return True
    ok = True
    with dove or st.container():
        for i, a in enumerate(avvisi):
            st.warning(a + ".")
            firma = hashlib.md5((str(R.get('firma_input', '')) + a).encode()).hexdigest()[:10]
            if not st.checkbox("Ho letto l'avviso e procedo", key=f"{P}_ok_{chiave}_{i}_{firma}"):
                ok = False
        if not ok:
            st.info("Proposta e referto disponibili dopo la conferma di lettura degli avvisi.")
    return ok


def _oltre_il_tetto(dose_proposta, tetto, peso=None):
    """Avviso quando la dose proposta esce dalla dose delle schede; stringa vuota altrimenti.

    Il tetto non limita la proposta: dice che con quella dose si va fuori dalla scheda tecnica
    (scelta di Marcello del 30/12/2026).
    """
    if tetto is None or dose_proposta <= tetto * 1.001:
        return ""
    return (f"Fuori scheda tecnica: la dose proposta, {ui.n(dose_proposta, 0)} mg"
            + (f" ({ui.n(dose_proposta / peso, 1)} mg/kg)" if peso else "")
            + f", supera la dose massima delle schede PIGATO, {ui.n(tetto, 0)} mg per somministrazione. "
              "Procedere è una scelta del clinico")


def _pannello_dapto(R, cima=None, grafico=None):
    # decisione sui valori a regime; quelli con le dosi già somministrate restano come riferimento
    mic = R['mic']
    auc, cmin = R.get('auc24_ss', R['auc24']), R.get('cmin_ss', R['cmin24'])
    ratio = auc / mic
    pd_ = models.PD_DAPTO
    tox = cmin >= pd_['Cmin_tox']
    grafico = {} if grafico is None else grafico
    grafico['soglie'] = [(pd_['Cmin_tox'], "Valle 24,3 mg/L (CPK, Bhavnani 2010)", charts.DANGER)]
    ok_s = ratio >= pd_['AUC_MIC_staph']
    ok_e = ratio >= pd_['AUC_MIC_entero']
    stato = ([
        {'k': "AUC24/MIC a regime · S. aureus (≥ 666)", 'v': ui.n(ratio, 0),
         's': "target raggiunto" if ok_s else "sotto target", 'stato': 'ok' if ok_s else 'ko'},
        {'k': "AUC24/MIC a regime · E. faecium (≥ 143)", 'v': ui.n(ratio, 0),
         's': "target raggiunto" if ok_e else "sotto target", 'stato': 'ok' if ok_e else 'ko'},
        {'k': "Cmin a regime (soglia CPK 24,3)", 'v': ui.n(cmin, 1), 'u': "mg/L",
         's': "rischio CPK" if tox else "sotto soglia", 'stato': 'ko' if tox else 'ok'},
    ])
    dose = R['storia'][-1]['dose']
    tau = R['tau_med'] or 24
    # Finestra tdm_targets.json: AUC24/MIC ≥ 666 (S. aureus); AUC24 > 939 mg·h/L e
    # Cmin ≥ 24,3 mg/L come limiti di sicurezza. PK lineare: dose ∝ AUC e Cmin.
    f_min = pd_['AUC_MIC_staph'] * mic / auc
    f_max = min(939.0 / auc, 0.9 * pd_['Cmin_tox'] / max(cmin, 1e-6))
    if f_min > 1:
        azione, f = "AUMENTA", f_min
    elif f_max < 1:
        azione, f = "RIDUCI", max(f_max, f_min)
    else:
        azione, f = "MANTIENI", 1.0
    nota_banda = ""
    if azione != "MANTIENI" and abs(f - 1) < 0.10 and f_min <= 1.0 / 0.9:
        # correzioni < 10% non cliniche: si mantiene, ma il motivo va scritto
        nota_banda = (f" — correzione calcolata {'+' if f > 1 else '−'}{ui.n(abs(f - 1) * 100, 0)}% "
                      f"(< 10%): mantenuta la dose nonostante "
                      + (f"AUC24 {ui.n(auc, 0)} > 939" if auc > 939 else
                         f"Cmin {ui.n(cmin, 1)} vicina a 24,3" if f < 1 else
                         f"AUC24/MIC {ui.n(ratio, 0)} < 666"))
        azione, f = "MANTIENI", 1.0
    dose_new = dose * f
    irraggiungibile = f_min > f_max
    dubbio = bool(R.get('avvisi_map'))
    tetto, riga_tetto = _tetto(R, tau)
    nota_tetto = _oltre_il_tetto(dose_new, tetto, R['peso'])
    testo = (f"{azione}: {ui.n(dose_new, 0)} mg ({ui.n(dose_new / R['peso'], 1)} mg/kg) ogni {ui.n(tau, 0)} h "
             f"(a regime AUC24 {ui.n(auc * f, 0)} mg·h/L, Cmin {ui.n(cmin * f, 1)} mg/L){nota_banda}")
    if not _conferma(R, [AVVISO_LIVELLI if dubbio else "", nota_tetto], 'dapto', cima):
        ui.schede(stato)
        return BLOCCATO
    grafico['proposta'] = _curva_proposta(R, dose_new, tau)
    pct = f" {'+' if f > 1 else '−'}{ui.n(abs(f - 1) * 100, 0)}%" if azione != "MANTIENI" else ""
    ui.proposta(
        azione + pct,
        f"{ui.n(dose_new, 0)} mg ({ui.n(dose_new / R['peso'], 1)} mg/kg) ogni {ui.n(tau, 0)} h",
        tetto=tetto,
        indicatori=[
            {'k': "AUC24/MIC a regime", 'att': ui.n(ratio, 0), 'pro': ui.n(ratio * f, 0),
             's': f"S. aureus ≥ 666: {'raggiunto' if ok_s else 'sotto target'} · "
                  f"E. faecium ≥ 143: {'raggiunto' if ok_e else 'sotto target'}", 'stato': 'ok' if ok_s else 'ko'},
            {'k': "AUC24 a regime", 'att': ui.n(auc, 0), 'pro': ui.n(auc * f, 0), 'u': "mg·h/L",
             's': f"limite 939: {'superato' if auc > 939 else 'rispettato'}", 'stato': 'ko' if auc > 939 else 'ok'},
            {'k': "Cmin a regime", 'att': ui.n(cmin, 1), 'pro': ui.n(cmin * f, 1), 'u': "mg/L",
             's': f"soglia CPK 24,3: {'rischio CPK' if tox else 'sotto soglia'}", 'stato': 'ko' if tox else 'ok'}],
        motivi=[f"Con le dosi già somministrate: AUC24 {ui.n(R['auc24'], 0)} mg·h/L, Cmin {ui.n(R['cmin24'], 1)} mg/L",
                riga_tetto],
        allerte=[AVVISO_LIVELLI if dubbio else "",
                 nota_tetto,
                 ("C" + nota_banda.lstrip(" —")[1:]) if nota_banda else "",
                 "Target AUC24/MIC 666 non raggiungibile senza superare AUC 939 o Cmin 24,3: valutare "
                 "alternativa terapeutica" if irraggiungibile else "",
                 "Cmin oltre la soglia CPK" if tox else ""],
        tono='stop' if (tox or irraggiungibile or dubbio or nota_tetto) else
             ('cambia' if (azione != "MANTIENI" or nota_banda) else 'ok'),
        dove=cima)
    return (f"A regime: AUC24/MIC {ui.n(ratio, 0)} (target ≥666 S. aureus; ≥143 E. faecium); AUC24 {ui.n(auc, 0)} mg·h/L "
            f"(limite 939); Cmin {ui.n(cmin, 1)} mg/L (soglia CPK 24,3). Con le dosi già somministrate: AUC24 "
            f"{ui.n(R['auc24'], 0)} mg·h/L, Cmin {ui.n(R['cmin24'], 1)} mg/L\n"
            + (f"{riga_tetto}\n" if riga_tetto else "")
            + (f"{nota_tetto}\n" if nota_tetto else "")
            + f"Proposta: {testo}\n")


# Valle della ciprofloxacina da tenere sotto i 2 mg/L: una sola soglia per la card, l'allerta e la
# proposta. Card e allerta segnavano rosso da 2 compresi mentre la proposta riduceva solo oltre 2.
CIPRO_CMIN_TOX = 2.0


def _pannello_cipro(R, cima=None, grafico=None):
    mic = R['mic']
    auc, cmax, cmin = (R.get('auc24_ss', R['auc24']), R.get('cmax_ss', R['cmax24']), R.get('cmin_ss', R['cmin24']))
    ratio = auc / mic
    ok = ratio >= models.PD_CIPRO['AUC_MIC_target']
    valle_alta = cmin >= CIPRO_CMIN_TOX
    grafico = {} if grafico is None else grafico
    grafico['soglie'] = [(CIPRO_CMIN_TOX, f"Valle {ui.n(CIPRO_CMIN_TOX, 0)} mg/L", charts.DANGER)]
    stato = ([
        {'k': "AUC24/MIC a regime (≥ 125)", 'v': ui.n(ratio, 0), 's': "target raggiunto" if ok else "sotto target",
         'stato': 'ok' if ok else 'ko'},
        {'k': "Cmax/MIC a regime (≥ 10)", 'v': ui.n(cmax / mic, 1), 's': f"Cmax {ui.n(cmax, 2)} mg/L"},
        {'k': f"Cmin a regime (tenere < {ui.n(CIPRO_CMIN_TOX, 0)})", 'v': ui.n(cmin, 2), 'u': "mg/L",
         'stato': 'ko' if valle_alta else 'ok',
         's': f"{'oltre' if valle_alta else 'sotto'} {ui.n(CIPRO_CMIN_TOX, 0)} mg/L"},
    ])
    dose = R['storia'][-1]['dose']
    tau = R['tau_med'] or 24
    if not ok:
        f, azione = 125 * mic / auc, "AUMENTA"
    elif valle_alta:
        f, azione = 0.75, "RIDUCI"
    else:
        f, azione = 1.0, "MANTIENI"
    dubbio = bool(R.get('avvisi_map'))
    tetto, riga_tetto = _tetto(R, tau)
    nota_tetto = _oltre_il_tetto(dose * f, tetto, R['peso'])
    testo = (f"{azione}: {ui.n(dose * f, 0)} mg ({ui.n(dose * f / R['peso'], 1)} mg/kg) ogni {ui.n(tau, 0)} h "
             f"(AUC24/MIC a regime {ui.n(ratio * f, 0)})")
    if not _conferma(R, [AVVISO_LIVELLI if dubbio else "", nota_tetto], 'cipro', cima):
        ui.schede(stato)
        return BLOCCATO
    grafico['proposta'] = _curva_proposta(R, dose * f, tau)
    ui.proposta(
        azione + (f" {'+' if f > 1 else '−'}{ui.n(abs(f - 1) * 100, 0)}%" if azione != "MANTIENI" else ""),
        f"{ui.n(dose * f, 0)} mg ({ui.n(dose * f / R['peso'], 1)} mg/kg) ogni {ui.n(tau, 0)} h",
        tetto=tetto,
        indicatori=[
            {'k': "AUC24/MIC a regime", 'att': ui.n(ratio, 0), 'pro': ui.n(ratio * f, 0),
             's': f"target ≥ 125: {'raggiunto' if ok else 'sotto target'}", 'stato': 'ok' if ok else 'ko'},
            {'k': "Cmax/MIC a regime", 'att': ui.n(cmax / mic, 1), 'pro': ui.n(cmax * f / mic, 1),
             's': f"target ≥ 10 · Cmax {ui.n(cmax, 2)} mg/L"},
            {'k': "Cmin a regime", 'att': ui.n(cmin, 2), 'pro': ui.n(cmin * f, 2), 'u': "mg/L",
             's': f"tenere < {ui.n(CIPRO_CMIN_TOX, 0)}: {'oltre' if valle_alta else 'sotto'} soglia",
             'stato': 'ko' if valle_alta else 'ok'}],
        motivi=[f"Con le dosi già somministrate: AUC24/MIC {ui.n(R['auc24'] / mic, 0)}, Cmin {ui.n(R['cmin24'], 2)} mg/L",
                riga_tetto],
        allerte=[AVVISO_LIVELLI if dubbio else "",
                 nota_tetto,
                 f"Cmin ≥ {ui.n(CIPRO_CMIN_TOX, 0)} mg/L" if valle_alta else ""],
        tono='stop' if (dubbio or nota_tetto) else None, dove=cima)
    st.caption("Nessuna soglia AUC di neurotossicità validata per i fluorochinoloni.")
    return (f"A regime: AUC24/MIC {ui.n(ratio, 0)} (target ≥125); Cmax {ui.n(cmax, 2)} mg/L "
            f"(Cmax/MIC {ui.n(cmax / mic, 1)}); Cmin {ui.n(cmin, 2)} mg/L\n"
            + (f"{riga_tetto}\n" if riga_tetto else "")
            + (f"{nota_tetto}\n" if nota_tetto else "")
            + f"Proposta: {testo}\n")


def _pannello_ceftriaxone(R, cima=None, grafico=None):
    """
    Il modello stima la concentrazione totale, che è quella dosata in laboratorio. La libera si
    ricava dalla totale con l'equazione di legame saturabile dell'app, la stessa del referto.
    Target: frazione libera ≥ 4 × MIC per tutto l'intervallo (Guilhaumou 2019, la fonte dei
    target del referto; è anche il target più stringente di Hartman). Soglia di tossicità: valle
    totale > 100 mg/L (Le Turnier 2019), debole e non validata nel bambino.

    L'albumina è obbligatoria (scelta di Marcello del 30/12/2026): il legame è saturabile e la
    frazione libera dipende dall'albumina, quindi assumerne una sposta la dose proposta di circa
    una volta e mezza fra 2,7 e 4,5 g/dL. Senza albumina il pannello non propone nulla.
    """
    mic = R['mic']
    cmin = R.get('cmin_ss', R['cmin24'])          # valle TOTALE a regime
    cmax = R.get('cmax_ss', R['cmax24'])
    alb_gl = R['alb'] * 10.0 if R.get('alb') else None
    grafico = {} if grafico is None else grafico
    # la curva è la concentrazione totale: la soglia di Le Turnier è sulla totale
    tox = rules.REGOLE['ceftriaxone']['tox']
    grafico['soglie'] = [(tox, f"Valle totale {ui.n(tox, 0)} mg/L (Le Turnier 2019)", charts.DANGER)]
    if alb_gl is None:
        st.warning("Albumina obbligatoria per il calcolo della valle libera del ceftriaxone. Legame proteico "
                   "saturabile, frazione libera dipendente dall'albumina: fra 2,7 e 4,5 g/dL la dose proposta "
                   "varia di circa una volta e mezza. Nessun valore assunto.")
        return BLOCCATO
    cu, fu, alb_usata, _ = rules.concentrazione_libera(cmin, alb_gl, 'ceftriaxone')
    bersaglio = 4.0 * mic
    ok = cu >= bersaglio
    ct_min = rules.totale_per_libera(bersaglio, alb_gl, 'ceftriaxone')
    if ct_min < tox:
        grafico['fascia'] = (ct_min, tox, f"Fascia della valle: libera ≥ 4 × MIC (totale {ui.n(ct_min, 1)}–{ui.n(tox, 0)} mg/L)")
    tossico = cmin > rules.REGOLE['ceftriaxone']['tox']
    stato = ([
        {'k': "Valle libera a regime (≥ 4 × MIC)", 'v': ui.n(cu, 2), 'u': "mg/L",
         's': f"bersaglio {ui.n(bersaglio, 2)} mg/L", 'stato': 'ok' if ok else 'ko'},
        {'k': "Valle totale a regime", 'v': ui.n(cmin, 1), 'u': "mg/L",
         's': f"frazione libera {ui.n(fu * 100, 1)}%", 'stato': 'ko' if tossico else 'ok'},
        {'k': "Picco totale a regime", 'v': ui.n(cmax, 1), 'u': "mg/L"},
    ])
    dose = R['storia'][-1]['dose']
    tau = R['tau_med'] or 24
    if tossico:
        f, azione = 0.75, "RIDUCI"
    elif not ok:
        # il legame è saturabile, quindi la libera non è proporzionale alla dose: il fattore si
        # cerca sulla totale che dà la libera bersaglio
        ct_bersaglio = rules.totale_per_libera(bersaglio, alb_gl, 'ceftriaxone')
        f, azione = ct_bersaglio / cmin if cmin else 1.0, "AUMENTA"
    else:
        f, azione = 1.0, "MANTIENI"
    dubbio = bool(R.get('avvisi_map'))
    tetto, riga_tetto = _tetto(R, tau)
    nota_tetto = _oltre_il_tetto(dose * f, tetto, R['peso'])
    testo = f"{azione}: {ui.n(dose * f, 0)} mg ({ui.n(dose * f / R['peso'], 1)} mg/kg) ogni {ui.n(tau, 0)} h"
    cu_new = rules.concentrazione_libera(cmin * f, alb_gl, 'ceftriaxone')[0]
    indicatori = [
        {'k': "Valle libera a regime", 'att': ui.n(cu, 2), 'pro': ui.n(cu_new, 2), 'u': "mg/L",
         's': f"≥ 4 × MIC = {ui.n(bersaglio, 2)}: {'raggiunto' if ok else 'sotto target'}", 'stato': 'ok' if ok else 'ko'},
        {'k': "Valle totale a regime", 'att': ui.n(cmin, 1), 'pro': ui.n(cmin * f, 1), 'u': "mg/L",
         's': f"soglia 100: {'superata' if tossico else 'sotto soglia'}", 'stato': 'ko' if tossico else 'ok'},
        {'k': "Picco totale a regime", 'att': ui.n(cmax, 1), 'pro': ui.n(cmax * f, 1), 'u': "mg/L"}]
    motivi = [f"Frazione libera attuale {ui.n(fu * 100, 1)}% con albumina {ui.n(alb_usata / 10.0, 1)} g/dL inserita",
              f"Con le dosi già somministrate: valle totale {ui.n(R['cmin24'], 1)} mg/L",
              riga_tetto]
    if azione == "AUMENTA":
        motivi.append("Legame proteico saturabile: la concentrazione libera cresce più che in proporzione "
                      "alla dose. Fattore di dose calcolato invertendo l'equazione di legame, non dal "
                      "rapporto fra le concentrazioni libere.")
    if not _conferma(R, [AVVISO_LIVELLI if dubbio else "", nota_tetto], 'ceftriaxone', cima):
        ui.schede(stato)
        return BLOCCATO
    grafico['proposta'] = _curva_proposta(R, dose * f, tau)
    ui.proposta(
        azione + (f" {'+' if f > 1 else '−'}{ui.n(abs(f - 1) * 100, 0)}%" if azione != "MANTIENI" else ""),
        f"{ui.n(dose * f, 0)} mg ({ui.n(dose * f / R['peso'], 1)} mg/kg) ogni {ui.n(tau, 0)} h",
        motivi=motivi, tetto=tetto, indicatori=indicatori,
        allerte=[AVVISO_LIVELLI if dubbio else "",
                 nota_tetto,
                 "Valle totale oltre 100 mg/L" if tossico else ""],
        tono='stop' if (dubbio or nota_tetto) else None, dove=cima)
    st.caption("Soglia di tossicità: valle totale > 100 mg/L (Le Turnier 2019, 196 adulti trattati ad alte "
               "dosi per infezione del SNC, OR 4,06, sensibilità 40% e specificità 85% su un esito "
               "composito). Non è validata nel bambino.")
    return (f"A regime: valle libera {ui.n(cu, 2)} mg/L (bersaglio 4 × MIC {ui.n(bersaglio, 2)}); valle totale "
            f"{ui.n(cmin, 1)} mg/L (soglia 100), frazione libera {ui.n(fu * 100, 1)}%; picco totale "
            f"{ui.n(cmax, 1)} mg/L. Con le dosi già somministrate: valle totale {ui.n(R['cmin24'], 1)} mg/L\n"
            + (f"{riga_tetto}\n" if riga_tetto else "")
            + (f"{nota_tetto}\n" if nota_tetto else "")
            + f"Proposta: {testo}\n")


def _pannello_dalba(R, t0, cima=None, grafico=None):
    pr, par, storia, livelli = R['prior'], R['par'], R['storia'], R['livelli']
    tetto, riga_tetto = _tetto(R, 24.0)
    grafico = {} if grafico is None else grafico
    with st.container(border=True):
        st.markdown("#### Forecast — prossima dose")
        if riga_tetto:
            st.caption(riga_tetto)
        a, b, c = st.columns(3, vertical_alignment="bottom")
        target = a.selectbox("Target", ["fAUC24/MIC ≥ 111,1 (target da Cojutti 2021)",
                                        "100% fT > 4×MIC (target da Baiardi 2025)"],
                             key=f"{P}_fc_target")
        mic_lab = b.selectbox("MIC", list(models.DALBA_MIC_OPZIONI) + ["MIC del paziente"], key=f"{P}_fc_mic")
        mic_fc = R['mic'] if mic_lab == "MIC del paziente" else models.DALBA_MIC_OPZIONI[mic_lab]
        fu = c.number_input("Frazione libera", 0.01, 0.2, models.DALBA_FU, 0.01, key=f"{P}_fc_fu")
        if target.startswith("100%"):
            soglia = models.dalba_soglia_4xmic(mic_fc, fu)
        else:
            soglia = models.dalba_soglia_auc(models.DALBA_TARGET_FAUC_MIC, mic_fc, fu)
        st.info(f"Soglia di concentrazione totale: {ui.n(soglia, 2)} mg/L (MIC {ui.n(mic_fc, 4)}, fu {ui.n(fu, 2)}).")
        grafico['soglie'] = [(soglia, f"Soglia {ui.n(soglia, 2)} mg/L", charts.DANGER)]
        t_val = max(livelli[-1]['ore'], storia[-1]['ore'])
        c_att = float(conc(par, storia, t_val, pr['t_inf'])[0])
        t_x = tempo_sotto_soglia(par, storia, soglia, t_val, t_val + 2400, passo=2.0, t_inf=pr['t_inf'])
        motivi = [f"Soglia {ui.n(soglia, 2)} mg/L ({target.split(' (')[0]}, MIC {ui.n(mic_fc, 4)}, fu {ui.n(fu, 2)})",
                  f"Concentrazione stimata all'ultimo livello: {ui.n(c_att, 1)} mg/L"]
        dubbio = bool(R.get('avvisi_map'))
        if not _conferma(R, [AVVISO_LIVELLI if dubbio else ""], 'dalba', cima):
            return BLOCCATO
        allerte = [AVVISO_LIVELLI] if dubbio else []
        if t_x is None:
            esito = "soglia non raggiunta entro 100 giorni"
            ui.proposta("MANTIENI", "nessuna dose aggiuntiva prevista entro 100 giorni", motivi, allerte,
                        tono='stop' if dubbio else None, dove=cima)
        elif t_x <= t_val + 0.5:
            esito = f"concentrazione già sotto soglia ({ui.n(c_att, 2)} mg/L)"
            ui.proposta("DOSE AGGIUNTIVA", "ora: concentrazione già sotto soglia", motivi, allerte,
                        tono='stop', dove=cima)
        else:
            data_x = t0 + timedelta(hours=t_x)
            esito = f"sotto soglia il {data_x.strftime('%d/%m/%Y %H:%M')} (fra {ui.n((t_x - t_val) / 24, 1)} giorni)"
            ui.proposta("DOSE AGGIUNTIVA", f"entro il {data_x.strftime('%d/%m/%Y')}",
                        motivi + [f"Sotto soglia il {data_x.strftime('%d/%m/%Y %H:%M')} "
                                  f"(fra {ui.n((t_x - t_val) / 24, 1)} giorni)"],
                        allerte, tono='stop' if dubbio else None, dove=cima)
        sim = st.checkbox("Simula una dose aggiuntiva", key=f"{P}_fc_sim")
        if sim:
            a, b, c = st.columns(3, vertical_alignment="bottom")
            dnew = a.date_input("Data", value=(t0 + timedelta(hours=t_val + 24)).date(), format="DD/MM/YYYY",
                                key=f"{P}_fc_data")
            onew = b.time_input("Ora", value=datetime.strptime("10:00", "%H:%M").time(), key=f"{P}_fc_ora")
            tetto_mg = tetto if tetto else 1500.0
            mg = c.number_input("Dose (mg)", 50.0, float(tetto_mg), float(min(1500.0, tetto_mg)), 50.0,
                                key=f"{P}_fc_dose", help=riga_tetto or None)
            t_new = (datetime.combine(dnew, onew) - t0).total_seconds() / 3600
            s2 = sorted(storia + [{'ore': t_new, 'dose': mg, 'tinf': pr['t_inf']}], key=lambda x: x['ore'])
            tx2 = tempo_sotto_soglia(par, s2, soglia, t_new, t_new + 2400, passo=2.0, t_inf=pr['t_inf'])
            if tx2:
                st.success(f"Con {ui.n(mg, 0)} mg la concentrazione resta sopra soglia fino al "
                           f"{(t0 + timedelta(hours=tx2)).strftime('%d/%m/%Y')}.")
            tg = np.linspace(0, (tx2 or t_new + 500) + 48, 1000)
            st.plotly_chart(charts.forecast("Dalbavancina", tg, conc(par, s2, tg, pr['t_inf']), soglia, s2, [t_new]),
                            width="stretch", theme=None)
    return (f"Forecast con il modello {R['modello'].split(' — ')[0]} ({target}, MIC {ui.n(mic_fc, 4)}): "
            f"soglia {ui.n(soglia, 2)} mg/L, {esito}\n"
            + (f"{riga_tetto}\n" if riga_tetto else ""))


def _simula_regime(par, storia, dose, tau, tinf, t_start, n_dosi=5):
    """Prosegue con n dosi uguali da t_start; metriche sull'ultimo intervallo."""
    s2 = list(storia) + [{'ore': t_start + i * tau, 'dose': dose, 'tinf': tinf} for i in range(n_dosi)]
    tl = t_start + (n_dosi - 1) * tau
    picco = float(conc(par, s2, tl + tinf + 0.5, tinf)[0])
    valle = float(conc(par, s2, tl + tau - 0.01, tinf)[0])
    auc, _, _ = metriche_finestra(par, s2, tl, tau, tinf)
    return picco, valle, auc * 24.0 / tau


def _arrotonda_amino(mg, farmaco, verso='vicino'):
    passo = 10 if farmaco == 'Amikacina' else (5 if mg >= 50 else 1)
    n = math.floor(mg / passo) if verso == 'giu' else round(mg / passo)
    return max(passo, n * passo)


def _pannello_amino(R, t0, cima=None, grafico=None):
    farmaco, par, storia = R['farmaco'], R['par'], R['storia']
    soglie = models.AMINO_SOGLIE[farmaco]
    picco_fc = models.AMINO_PICCO_FC.get(farmaco) if _fibrosi(R) else None
    picco = picco_fc or soglie['picco']
    # chiave propria in fibrosi cistica: altrimenti resta in pagina il valore dell'altro intervallo
    k_fc = '_fc' if picco_fc else ''
    mic = R['mic']
    tinf = storia[-1].get('tinf', 0.5)
    grafico = {} if grafico is None else grafico
    with st.container(border=True):
        st.markdown("#### Previsioni e proposta di regime")
        a, b, c = st.columns(3, vertical_alignment="bottom")
        obiettivo = a.number_input("Obiettivo picco/MIC", 4.0, 20.0, float(soglie['cmax_mic'][1]), 1.0,
                                   key=f"{P}_am_obj")
        p_lo = b.number_input("Picco minimo (mg/L)", 1.0, 120.0, float(picco[0]), 1.0,
                              key=f"{P}_am_plo{k_fc}")
        p_hi = c.number_input("Picco massimo (mg/L)", 1.0, 150.0, float(picco[1]), 1.0,
                              key=f"{P}_am_phi{k_fc}",
                              help="Tobramicina in fibrosi cistica: 20–40 mg/L (Harwood 2026). Negli altri "
                                   "casi, intervallo pratico pediatrico.")
        d, e = st.columns(2, vertical_alignment="bottom")
        valle_max = d.number_input("Valle massima (mg/L)", 0.1, 10.0, float(soglie['valle']), 0.1,
                                   key=f"{P}_am_valle",
                                   help="Valore predefinito, finestra libera: 1 mg/L (gentamicina, "
                                        "tobramicina), 5 mg/L (amikacina). Target di valle pediatrici più "
                                        "bassi (≤0,5 / ≤2,5).")
        tau_att = e.number_input("Intervallo attuale (h)", 6.0, 96.0, float(round(R['tau_med'] or 24)), 6.0,
                                 key=f"{P}_am_tau")
        lo_eff = max(obiettivo * mic, p_lo)
        hi_eff = max(p_hi, lo_eff)
        st.caption(f"Picco obiettivo: {ui.n(lo_eff, 1)}–{ui.n(hi_eff, 1)} mg/L (il più alto tra picco minimo e "
                   f"{ui.n(obiettivo, 0)}×MIC).")
        grafico.update(tau_att=tau_att, soglie=[(valle_max, f"Valle {ui.n(valle_max, 1)} mg/L", charts.DANGER)],
                       fascia=(lo_eff, hi_eff, f"Picco obiettivo {ui.n(lo_eff, 1)}–{ui.n(hi_eff, 1)} mg/L, "
                                               "30 min dopo l'infusione"))
        t_last = storia[-1]['ore']
        t_lib = tempo_sotto_soglia(par, storia, valle_max, t_last + tinf, t_last + 240, 0.1, tinf)
        dose_att = storia[-1]['dose']
        pk_att = _simula_regime(par, storia, dose_att, tau_att, tinf, t_last + tau_att)
        cmax_ult = float(conc(par, storia, t_last + tinf + 0.5, tinf)[0])
        ui.schede([
            {'k': "Picco con le dosi già somministrate", 'v': ui.n(cmax_ult, 1), 'u': "mg/L",
             's': "dopo l'ultima dose, 30 min dalla fine dell'infusione"},
            {'k': "Picco/MIC con le dosi già somministrate", 'v': ui.n(cmax_ult / mic, 1), 'stato': 'ok' if cmax_ult / mic >= obiettivo else 'ko',
             's': f"obiettivo ≥ {ui.n(obiettivo, 0)}"},
            {'k': f"Sotto {ui.n(valle_max, 1)} mg/L dopo", 'v': ui.n(t_lib - t_last, 1) if t_lib else "> 240", 'u': "h",
             's': (t0 + timedelta(hours=t_lib)).strftime('%d/%m/%Y %H:%M') if t_lib else None},
            {'k': "AUC24 a regime", 'v': ui.n(pk_att[2], 0), 'u': "mg·h/L", 's': "continuando con la dose attuale"},
        ])

        # il tetto si legge all'intervallo di riferimento del servizio (24 h) e vale per ogni
        # somministrazione: negli schemi a intervallo esteso la dose per dose non cambia
        tetto, riga_tetto = _tetto(R, models.AMINO_INTERVALLO)
        if riga_tetto:
            st.caption(riga_tetto)
        if lo_eff <= pk_att[0] <= hi_eff:
            dose_obj = dose_att
        else:
            mid = (lo_eff + hi_eff) / 2 if hi_eff > lo_eff else lo_eff * 1.1
            dose_obj = _arrotonda_amino(dose_att * mid / max(pk_att[0], 1e-6), farmaco)
        nota_tetto = _oltre_il_tetto(dose_obj, tetto, R['peso'])
        t_ripresa = t_last + max(tau_att, (t_lib - t_last) if t_lib else tau_att)
        righe, scelta = [], None
        for tau in (24, 36, 48, 72):
            for dose in sorted({dose_att, dose_obj}, key=lambda x: (x != dose_obj, x)):
                pk = _simula_regime(par, storia, dose, tau, tinf, t_ripresa)
                ok = pk[1] < valle_max and lo_eff * 0.95 <= pk[0] <= hi_eff * 1.05
                righe.append({"Dose (mg)": dose, "mg/kg": round(dose / R['peso'], 1), "Ogni (h)": tau,
                              "Picco": round(pk[0], 1), "Picco/MIC": round(pk[0] / mic, 1),
                              "Valle": round(pk[1], 2), "AUC24": round(pk[2]), "OK": "sì" if ok else "no"})
                if ok and scelta is None:
                    scelta = righe[-1]
        st.dataframe(pd.DataFrame(righe), width="stretch", hide_index=True,
                     column_order=["Dose (mg)", "Ogni (h)", "Picco", "Valle", "OK", "Picco/MIC", "mg/kg", "AUC24"],
                     column_config={c: st.column_config.NumberColumn(format="localized")
                                    for c in ("Dose (mg)", "mg/kg", "Picco", "Picco/MIC", "Valle", "AUC24")})
        st.caption("Valori previsti allo stato stazionario: picco e valle in mg/L, AUC24 in mg·h/L. Includono "
                   "l'accumulo fra dosi successive, assente alla prima dose.")
        dubbio = bool(R.get('avvisi_map'))
        nota_scelta = _oltre_il_tetto(scelta['Dose (mg)'], tetto, R['peso']) if scelta else nota_tetto
        if not _conferma(R, [AVVISO_LIVELLI if dubbio else "", nota_scelta], 'amino', cima):
            return BLOCCATO
        if scelta:
            d_s, t_s = scelta['Dose (mg)'], scelta['Ogni (h)']
            grafico['proposta'] = _curva_proposta(R, d_s, t_s, t_ripresa)
            if d_s == dose_att and t_s == tau_att:
                az = "MANTIENI"
            elif d_s != dose_att:
                az = ("AUMENTA" if d_s > dose_att else "RIDUCI") + f" {'+' if d_s > dose_att else '−'}" \
                     f"{ui.n(abs(d_s / dose_att - 1) * 100, 0)}%" + (" E CAMBIA INTERVALLO" if t_s != tau_att else "")
            else:
                az = "ALLUNGA INTERVALLO" if t_s > tau_att else "ACCORCIA INTERVALLO"
            ui.proposta(az, f"{ui.n(d_s, 0)} mg ({ui.n(scelta['mg/kg'], 1)} mg/kg) ogni {t_s} h",
                        tetto=tetto,
                        indicatori=[
                            {'k': "Picco a regime", 'att': ui.n(pk_att[0], 1), 'pro': ui.n(scelta['Picco'], 1),
                             'u': "mg/L", 's': f"obiettivo {ui.n(lo_eff, 1)}–{ui.n(hi_eff, 1)} · "
                                               f"picco/MIC {ui.n(scelta['Picco/MIC'], 1)}"},
                            {'k': "Valle a regime", 'att': ui.n(pk_att[1], 2), 'pro': ui.n(scelta['Valle'], 2),
                             'u': "mg/L", 's': f"obiettivo < {ui.n(valle_max, 1)}"},
                            {'k': "AUC24 a regime", 'att': ui.n(pk_att[2], 0), 'pro': ui.n(scelta['AUC24'], 0),
                             'u': "mg·h/L"}],
                        motivi=[f"Con le dosi già somministrate: picco {ui.n(cmax_ult, 1)} mg/L",
                                f"Prossima dose quando il livello è sotto {ui.n(valle_max, 1)} mg/L"
                                + (f": dal {(t0 + timedelta(hours=t_lib)).strftime('%d/%m/%Y %H:%M')}" if t_lib else "")],
                        allerte=([AVVISO_LIVELLI] if dubbio else []) + ([nota_scelta] if nota_scelta else []),
                        tono='stop' if (dubbio or nota_scelta) else None, dove=cima)
            prop = (f"Proposta: {ui.n(scelta['Dose (mg)'], 0)} mg ({ui.n(scelta['mg/kg'], 1)} mg/kg) ogni "
                    f"{scelta['Ogni (h)']} h (picco previsto a regime {ui.n(scelta['Picco'], 1)} mg/L, "
                    f"picco/MIC {ui.n(scelta['Picco/MIC'], 1)}, valle a regime {ui.n(scelta['Valle'], 2)} mg/L)")
        else:
            ui.proposta("NESSUN REGIME ADEGUATO", "",
                        allerte=["Nessuna combinazione della tabella soddisfa insieme picco/MIC e valle: valutare "
                                 "intervallo più lungo, obiettivo diverso o alternativa terapeutica"], dove=cima)
            prop = "Nessun regime della tabella soddisfa insieme i due criteri."
        nota_auc = ""
        if farmaco == 'Tobramicina' and _fibrosi(R):
            cambia = scelta and (scelta['Dose (mg)'], scelta['Ogni (h)']) != (dose_att, tau_att)
            nota_auc = (f"AUC24 a regime {ui.n(pk_att[2], 0)} mg·h/L"
                        + (f", {ui.n(scelta['AUC24'], 0)} con il regime proposto" if cambia else "")
                        + "; intervallo proposto in fibrosi cistica 80–120 mg·h/L, da confermare (Harwood 2026)")
            st.caption(nota_auc + ".")
    return (f"Picco con le dosi già somministrate {ui.n(cmax_ult, 1)} mg/L (picco/MIC {ui.n(cmax_ult / mic, 1)}; obiettivo ≥ "
            f"{ui.n(obiettivo, 0)}); sotto {ui.n(valle_max, 1)} mg/L dopo "
            f"{ui.n(t_lib - t_last, 1) + ' h' if t_lib else '> 240 h'}\n"
            + (f"{riga_tetto}\n" if riga_tetto else "")
            + (f"{nota_scelta}\n" if nota_scelta else "")
            + f"{prop}\n"
            + (f"{nota_auc}\n" if nota_auc else ""))

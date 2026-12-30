"""
Modulo referto di consulenza TDM (35 farmaci di tdm_targets.json).

Dati biometrici → funzione renale (formula per età) → terapia in atto →
livelli → sede (penetrazione PIGATO) → patogeno e MIC (misurata o breakpoint
EUCAST in empirica) → proposta (riduci / mantieni / aumenta / sospendi) che
l'operatore conferma o modifica → testo del referto → storico JSON.
"""

import hashlib
import json
import math
from datetime import date, datetime
from pathlib import Path

import pandas as pd
import streamlit as st

from . import models, renal, rules, storage, ui

MODULO = 'referto'
P = 'r'
DATA = Path(__file__).parent / 'data'


@st.cache_data
def _dati():
    tdm = json.loads((DATA / 'tdm_targets.json').read_text(encoding='utf-8'))
    pen = json.loads((DATA / 'penetration.json').read_text(encoding='utf-8'))
    bp = json.loads((DATA / 'breakpoints.json').read_text(encoding='utf-8'))
    return tdm, pen, bp


def _k(x):
    return f"{P}_{x}"


SEDE_PROSA = {'cns': 'SNC/liquor', 'lung': 'polmone', 'bone': 'osso', 'skin': 'cute e tessuti molli',
              'abdomen': 'addome/peritoneo', 'eye': 'occhio', 'urine': 'urine'}

WIDGETS_PAZ =['eta_unita', 'eta_val', 'peso', 'altezza', 'crea', 'cys', 'muscolo', 'steroidi', 'eg', 'rrt', 'albumina', 'aki',
              'fibrosi',
              'codice', 'sesso']


def _pulisci(tutto=True):
    for k in list(st.session_state.keys()):
        if k.startswith(f"{P}_") and k not in (f"{P}_farmaco", f"{P}_ultimo_file", f"{P}_msg"):
            if tutto or k not in (_k('codice'), _k('sesso')):
                st.session_state.pop(k, None)


def _widget_da_json(dati):
    _pulisci()
    st.session_state[_k('codice')] = dati.get('codice_paziente', '') or ''
    st.session_state[_k('sesso')] = dati.get('sesso') or None
    ult = dati['monitoraggi'][-1] if dati.get('monitoraggi') else None
    if not ult:
        return
    if ult.get('eta_giorni') is not None:
        st.session_state[_k('eta_unita')] = 'Anni'
        st.session_state[_k('eta_val')] = round(ult['eta_giorni'] / 365.25, 2)
    for campo, w in (('peso', 'peso'), ('altezza', 'altezza'), ('creatinina', 'crea'), ('eg_sett', 'eg'),
                     ('cistatina', 'cys'), ('albumina', 'albumina')):
        if ult.get(campo) is not None:
            st.session_state[_k(w)] = float(ult[campo])
    for campo, w in (('muscolo_ridotto', 'muscolo'), ('glucocorticoidi', 'steroidi')):
        st.session_state[_k(w)] = bool(ult.get(campo))
    for campo in ('sede', 'gruppo', 'modalita', 'rrt'):
        if ult.get(campo) is not None:
            st.session_state[_k(campo)] = ult[campo]


def _agenti():
    tdm, _, _ = _dati()
    return sorted(tdm['agents'], key=lambda a: a['it'].lower())


FREQUENTI = ('vancomycin', 'meropenem', 'piperacillin-tazobactam', 'cefepime', 'linezolid', 'voriconazole')
PER_RIGA = 5   # farmaci per riga nella pagina di scelta


def _inizia(a):
    st.session_state[_k('farmaco')] = a['id']
    storage.reset(MODULO, a['it'])
    _pulisci()


def _pulsanti(agenti, prefisso):
    for i in range(0, len(agenti), PER_RIGA):
        for col, a in zip(st.columns(PER_RIGA), agenti[i:i + PER_RIGA]):
            if col.button(a['it'], key=f"{P}_{prefisso}_{a['id']}", width="stretch",
                          help=f"Indicazione: {a.get('ind_it') or a['ind']}"):
                _inizia(a)
                st.rerun()


def _scelta_farmaco():
    ui.passo("Passo 1")
    st.markdown("### Farmaco della consulenza")
    st.caption("Storico JSON caricabile dopo la scelta del farmaco. "
               "Il cambio di farmaco elimina i dati non scaricati.")
    ag = _agenti()
    per_id = {a['id']: a for a in ag}
    # la ricerca filtra mentre si scrive e apre la consulenza alla scelta
    scelto = st.selectbox("Cerca", list(per_id), index=None, format_func=lambda i: per_id[i]['it'],
                          placeholder="Nome del farmaco", key=f"{P}_sel_nome", width=420)
    if scelto:
        _inizia(per_id[scelto])
        st.rerun()
    st.markdown("**Frequenti**")
    with st.container(horizontal=True, key=f"{P}_frequenti"):
        for i in FREQUENTI:
            if st.button(per_id[i]['it'], key=f"{P}_freq_{i}", type="primary"):
                _inizia(per_id[i])
                st.rerun()
    classe = st.pills("Classe", sorted({a['g_it'] for a in ag}), key=f"{P}_sel_classe")
    _pulsanti([a for a in ag if not classe or a['g_it'] == classe], "sel")


def _fmt_ratio(r):
    if r is None:
        return "N/D"
    return ui.n(r, 0) if r >= 10 else (ui.n(r, 1) if r >= 1 else ui.n(r, 2))


def render():
    ui.intestazione("Referto TDM")
    st.caption(ui.AVVISO)
    fid = st.session_state.get(_k('farmaco'))
    if not fid:
        _scelta_farmaco()
        return
    tdm, PEN, BP = _dati()
    ag = next(a for a in tdm['agents'] if a['id'] == fid)
    regola = rules.REGOLE.get(fid, {'tipo': 'info', 'analita': ag['it'].lower()})
    nome = ag['it']

    sto, codice, sesso, sintesi, cambia, nuovo = storage.barra(MODULO, nome, P, "farmaco", _widget_da_json)

    def _cambia():
        _pulisci()
        st.session_state.pop(_k('farmaco'), None)
        storage.reset(MODULO)

    ui.conferma("cambia", "Cambiare farmaco?", ui.messaggio_perdita(
            storage.get(MODULO), f"Azzeramento del paziente in corso ({nome}) e ritorno alla selezione del "
                                 "farmaco."),
               _cambia, cambia)

    def _nuovo():
        _pulisci()
        storage.reset(MODULO, nome)
        st.session_state.pop(f'{P}_ultimo_file', None)
        st.session_state.pop(f'{P}_msg', None)

    ui.conferma("nuovo", "Iniziare un nuovo paziente?", ui.messaggio_perdita(
            sto, f"Azzeramento dei dati del paziente '{codice or 'senza codice'}'. Farmaco invariato: {nome}."),
               _nuovo, nuovo)
    if not codice or not sesso:
        st.warning("Codice paziente e sesso biologico obbligatori.")
        return

    with st.expander("Target e regole di aggiustamento"):
        st.markdown("**Target:** " + "; ".join(ag.get('tgt_it') or ag['tgt']))
        st.markdown("**Tossicità:** " + (ag.get('tox_it') or ag['tox']))
        if ag.get('dec_it'):
            st.markdown("**Riduzione:** " + "; ".join(ag['dec_it']))
        if ag.get('inc_it'):
            st.markdown("**Aumento:** " + "; ".join(ag['inc_it']))
        st.markdown("**Tempi:** " + (ag.get('tim_it') or ag['tim']))
        st.markdown("**Determinanti:** " + (ag.get('drv_it') or ag['drv']))
        st.caption("Fonte: " + (ag.get('src') or tdm['src']))

    # ---------------- Paziente ----------------
    ui.passo("Passo 2")
    st.markdown("### Paziente e funzione renale")
    with st.container(border=True):
        a, b, c = st.columns(3, vertical_alignment="bottom")
        unita = a.selectbox("Unità età", ["Anni", "Mesi", "Giorni"], key=_k('eta_unita'))
        eta_val = b.number_input(f"Età ({unita.lower()})", 0.0, {"Anni": 100.0, "Mesi": 1200.0, "Giorni": 36500.0}[unita],
                                 value=None, key=_k('eta_val'))
        peso = c.number_input("Peso (kg)", 0.3, 300.0, value=None, format="%.1f", key=_k('peso'))
        a, b, c = st.columns(3, vertical_alignment="bottom")
        altezza = a.number_input("Altezza (cm)", 25.0, 250.0, value=None, format="%.0f", key=_k('altezza'))
        crea = b.number_input("Creatinina (mg/dL)", 0.05, 25.0, value=None, step=0.01, format="%.2f", key=_k('crea'))
        gg = int(round(eta_val * {"Anni": 365.25, "Mesi": 30.44, "Giorni": 1}[unita])) if eta_val is not None else None
        eta = gg / 365.25 if gg is not None else None
        rrt = c.selectbox("Depurazione extrarenale", ["Nessuna", "CRRT", "Emodialisi intermittente",
                                                      "Dialisi peritoneale"], key=_k('rrt'))
        cys, musc, ster = ui.campi_cistatina(_k)
        albumina = None
        libera_calcolata = bool(regola.get('fu_sat')) or regola.get('analita') == 'oxacillina'
        # Per il ceftriaxone l'albumina è obbligatoria (scelta di Marcello del 30/12/2026): fra la
        # mediana PICU di Hartman, 2,7 g/dL, e l'albumina di riferimento dell'equazione di Tang,
        # 4,5 g/dL, la totale che raggiunge il bersaglio cambia di 1,6 volte. Per la cefazolina e
        # l'oxacillina resta facoltativa e il referto dichiara il valore assunto.
        alb_obbligatoria = regola.get('fu_sat') == 'ceftriaxone'
        if libera_calcolata or fid in rules.LEGAME_ALTO:
            aiuto = ("Obbligatoria per la stima della frazione libera. Legame proteico saturabile: la quota "
                     "libera aumenta al ridursi dell'albumina. Nessun valore assunto: la concentrazione "
                     "libera, e con essa la dose, varierebbe di 1,6 volte."
                     if alb_obbligatoria else
                     "Per la stima della frazione libera. Legame proteico saturabile: la quota libera aumenta "
                     "al ridursi dell'albumina. Se assente: albumina di riferimento del modello, dichiarata "
                     "nel referto."
                     if libera_calcolata else
                     "Sotto 2,5 g/dL: rischio di sottoesposizione, riportato nel referto (farmaco legato alle "
                     "proteine oltre il 90%).")
            albumina = st.number_input(
                "Albumina (g/dL)" if alb_obbligatoria else "Albumina (g/dL, facoltativa)",
                0.5, 7.0, value=None, step=0.1, format="%.1f", key=_k('albumina'), help=aiuto)
        # i modelli di legame proteico lavorano in g/L
        alb = albumina * 10 if albumina else None
        aki = False
        if rules.idrofilo(ag):
            aki = st.checkbox("Danno renale acuto da sepsi insorto da meno di 48 ore", key=_k('aki'),
                              help="Recupero frequente della funzione renale entro 48 ore: rischio di "
                                   "sottoesposizione, riportato nel referto. Dato non conservato nello "
                                   "storico: da confermare a ogni valutazione.")
        eg_sett = None
        if eta is not None and eta < 1:
            eg_sett = st.number_input("EG alla nascita (sett.)", 22.0, 42.0, value=None, key=_k('eg'))
    eg = renal.egfr_scelta(eta, sesso, peso, altezza, crea, eg_sett, cys, musc, ster) if (eta is not None and crea) else None
    ui.sintesi(sintesi, eta, peso, eg)
    if eg:
        ui.schede(ui.schede_egfr(eg))
        st.caption(eg['nota'])
        ui.avvisi_renali(eg)

    # ---------------- Terapia ----------------
    ui.passo("Passo 3")
    st.markdown("### Terapia in atto")
    tipo = regola['tipo']
    unita_dose = "MUI" if fid == 'colistin' else "mg"
    with st.container(border=True):
        a, b, c, d = st.columns(4, vertical_alignment="bottom")
        modalita = a.selectbox("Somministrazione", ["Infusione continua", "Infusione estesa", "Intermittente"],
                               index=0 if tipo in ('css', 'fauc') else 2, key=_k('modalita'))
        if modalita == "Infusione continua":
            dose_die = b.number_input(f"Dose giornaliera ({unita_dose}/die)", 0.0, 100000.0, value=None,
                                      step=0.5 if unita_dose == "MUI" else 50.0,
                                      key=_k('dose_die'))
            dose_som, tau, tinf = None, 24.0, 24.0
        else:
            dose_som = b.number_input(f"Dose per somministrazione ({unita_dose})", 0.0, 20000.0, value=None,
                                      step=0.5 if unita_dose == "MUI" else 10.0,
                                      key=_k('dose_som'))
            tau = c.number_input("Intervallo (h)", 1.0, 168.0, 8.0 if tipo == 'css' else 24.0, 1.0, key=_k('tau'))
            tinf = d.number_input("Durata infusione (h)", 0.05, 24.0, 3.0 if modalita == "Infusione estesa" else 0.5,
                                  0.05, key=_k('tinf'))
            dose_die = dose_som * 24.0 / tau if dose_som else None
        carico = st.checkbox("Previa dose di carico", value=(modalita == "Infusione continua"), key=_k('carico'))
        fibrosi = False
        if models.TETTI_ID.get(fid, fid) in models.TETTI_FIBROSI:
            fibrosi = st.checkbox("Fibrosi cistica", key=_k('fibrosi'),
                                  help="Tetti di dose in fibrosi cistica: tobramicina 10 mg/kg (max 600 mg "
                                       "per dose), amikacina 40 mg/kg, piperacillina 600 mg/kg al giorno (max "
                                       "24 g).")
        if fid == 'colistin':
            st.caption("Colistimetato: dose in MUI, anche nel referto.")
        if fid in models.TETTI_COMPONENTE:
            st.caption(f"Dose riferita alla componente {models.TETTI_COMPONENTE[fid]}, come nel tetto di dose.")
        if dose_die and peso:
            st.caption(f"Dose giornaliera {ui.n(dose_die, 0)} {unita_dose}/die = {ui.n(dose_die / peso, 1)} {unita_dose}/kg/die")

    # ---------------- Livelli ----------------
    ui.passo("Passo 4")
    st.markdown("### Livelli")
    lv = _input_livelli(tipo, regola, modalita, tau, tinf, nome)

    # ---------------- Sede, patogeno, MIC ----------------
    ui.passo("Passo 5")
    st.markdown("### Sede d'infezione, patogeno, MIC")
    pen_mol = PEN['molecules'].get(ag.get('pen') or '')
    with st.container(border=True):
        a, b = st.columns(2, vertical_alignment="bottom")
        sedi = ["sistemico"] + list(PEN['site_labels'])
        etich = {"sistemico": "Sangue / sistemica", **PEN['site_labels']}
        sede = a.selectbox("Sede", sedi, format_func=lambda s: etich[s], key=_k('sede'))
        kp, kp_info, kp_base, kp_fluido = None, None, None, False
        if sede != "sistemico":
            kp, kp_info, kp_base, kp_fluido = _penetrazione(pen_mol, sede, eta, PEN)
            kp = b.number_input("Rapporto sito/plasma (Kp)", 0.0, 200.0, value=kp, step=0.05, key=_k(f'kp_{sede}'),
                                help="Kp PIGATO: " + (BASE_KP.get(kp_base) or "rapporto sito/plasma")
                                     + ". Modificabile.")
            if kp_info:
                st.caption(kp_info)
        a, b = st.columns(2, vertical_alignment="bottom")
        gruppi_bp = BP['farmaci'].get(fid, {})
        # anche i gruppi con un target proprio ma senza breakpoint (fosfomicina: S. aureus, P. aeruginosa)
        gruppi = list(dict.fromkeys([*gruppi_bp, *regola.get('target_per_gruppo', ())]))
        gruppo = a.selectbox("Gruppo di patogeni", ["—"] + gruppi,
                             format_func=lambda g: BP['gruppi'].get(g, g), key=_k('gruppo'))
        patogeno = b.text_input("Patogeno (testo del referto)",
                                value=BP['gruppi'].get(gruppo, "") if gruppo != "—" else "", key=_k(f'patogeno_{gruppo}'))
        c, d = st.columns(2, vertical_alignment="center")
        empirica = c.radio("Terapia", ["Mirata (MIC misurata)", "Empirica (breakpoint EUCAST)"], key=_k('empirica'),
                           horizontal=True).startswith("Empirica")
        mic_def = None
        if empirica and gruppo != "—" and gruppo not in gruppi_bp:
            empirica = False          # senza breakpoint non c'è una MIC empirica da proporre
            st.caption(f"Nessun breakpoint di MIC EUCAST v16.1 per {BP['gruppi'][gruppo]}: necessaria la MIC misurata.")
        if empirica and gruppo != "—":
            bpg = gruppi_bp.get(gruppo, {})
            r_bp = bpg.get('R_men') if (sede == 'cns' and bpg.get('R_men') is not None) else bpg.get('R')
            if r_bp is None and bpg.get('ecoff') is not None:
                r_bp = bpg['ecoff']
                st.caption("Nessun breakpoint di MIC EUCAST per questo gruppo. Terapia empirica: ECOFF "
                           f"{ui.n(bpg['ecoff'], 3)} mg/L, dichiarato nel referto.")
            mic_def = float(r_bp) if r_bp is not None else None
            if sede == 'cns' and bpg.get('R_men') is not None:
                st.caption(f"Sede SNC: applicato il breakpoint EUCAST per meningite (R > {ui.n(bpg['R_men'], 3)}).")
            st.caption(f"EUCAST v16.1, {BP['gruppi'][gruppo]}"
                       + f": S ≤ {ui.n(bpg.get('S'), 3) if bpg.get('S') else '— (solo I)'}"
                       f", R > {ui.n(bpg.get('R'), 3) if bpg.get('R') else 'N/D'}"
                       + (f", ATU {ui.n(bpg['ATU'], 3)}" if bpg.get('ATU') else "")
                       + (f". {bpg['nota']}" if bpg.get('nota') else "")
                       + ". Terapia empirica: massima MIC ancora S/I.")
        mic = d.number_input("MIC (mg/L)", 0.0005, 512.0, value=mic_def, step=0.001, format="%.4f",
                             key=_k(f"mic_{gruppo}_{empirica}_{sede == 'cns'}"))
        mic_le = d.checkbox("Riportata come ≤", value=empirica, key=_k(f"micle_{empirica}"))
        if tipo in ('range', 'smx') and regola.get('target'):
            st.caption("Target espresso come concentrazione assoluta: MIC riportata solo nel commento.")

    # ---------------- Valutazione ----------------
    ui.passo("Passo 6")
    st.markdown("### Valutazione e proposta")
    # Livelli che non possono venire tutti dallo stesso intervallo: la valutazione si vede solo dopo
    # la spunta dell'avviso, i passi precedenti restano compilabili.
    if not lv.get('coerenza_ok', True):
        st.info("Valutazione e referto disponibili dopo la conferma di lettura dell'avviso sui livelli (passo "
                "4).")
        return
    if alb_obbligatoria and alb is None:
        st.warning("Albumina obbligatoria (passo 2) per il calcolo della frazione libera del ceftriaxone. "
                   "Legame proteico saturabile: fra 2,7 e 4,5 g/dL la concentrazione libera varia di circa "
                   "1,6 volte, e con essa la dose proposta.")
        return
    # Concentrazione che quella dose non può dare, secondo la clearance e il volume della scheda
    # tecnica: stesso avviso con spunta, perché è ancora un livello da controllare.
    lv['plausibilita'], lv['pk_attesa'] = _plausibilita(
        lv, fid, dose_die, tau, tinf, peso, eta, altezza, sesso, eg,
        rrt != "Nessuna", modalita == "Infusione continua", unita_dose, eg_sett=eg_sett)
    ok = True
    for i, a in enumerate(lv['plausibilita']):
        st.warning(a + ".")
        f = hashlib.md5(a.encode()).hexdigest()[:10]
        if not st.checkbox("Ho letto l'avviso e procedo", key=_k(f'ok_plaus_{i}_{f}')):
            ok = False
    if not ok:
        st.info("Valutazione e referto disponibili dopo la conferma di lettura dell'avviso.")
        return
    val = _valuta(tipo, regola, lv, mic, kp, sede, dose_die, BP, gruppo, fid, eta, alb,
                  kp_libero=kp_base == 'free', kp_fluido=kp_fluido,
                  fu_pen=(pen_mol or {}).get('fu'), fibrosi=fibrosi)
    if val.get('errore'):
        st.info(val['errore'])
        return
    rene_txt = rules.descrivi_rene(eg['valore'] if eg else None, eta)
    tau_n = regola.get('tau_accorcia')
    if val['azione'] == 'ACCORCIA INTERVALLO' and not (modalita == "Intermittente" and tau and tau > tau_n):
        # intervallo già breve (o infusione continua): si aumenta la dose come da fascia inferiore
        val['azione'], val['pct'] = 'AUMENTA', 25
        val['nota_interv'] = f"intervallo già ≤ {tau_n} h: si propone +25%"
    if val['azione'] == 'ACCORCIA INTERVALLO':
        nuova_dose = dose_die * tau / tau_n if dose_die else None   # stessa dose, più frequente
    else:
        nuova_dose = rules.arrotonda_dose(dose_die * (1 + val['pct'] / 100)) if (dose_die and val['pct'] not in (None, -100)) else None
    # Tetto di dose: la dose più alta delle schede PIGATO per quel farmaco e quell'età. Non limita la
    # proposta: se la dose la supera, il referto avvisa che si va fuori dalla scheda tecnica.
    tetto_die, tetto_fonte = models.tetto_dose_die(fid, gg, peso, tau or 24.0, fibrosi) if gg is not None else (None, "")
    val['tetto'] = (f"Tetto di dose: {ui.n(tetto_die, 0)} {unita_dose}/die"
                    + (f" ({ui.n(tetto_die / peso, 1)} {unita_dose}/kg/die)" if peso else "")
                    + f" — {tetto_fonte}") if tetto_die else None
    _mostra_valutazione(val, regola, _regime_default(nuova_dose, modalita, tau, unita_dose, val['azione'], tau_n)
                        if val['azione'] not in ('MANTIENI', 'DOSE AGGIUNTIVA') else "")
    firma = _firma_widget(val, nuova_dose, mic, kp, sede, lv.get('conc'), dose_die, modalita,
                          tau, tau_n, unita_dose, rene_txt, fid)
    with st.container(border=True):
        a, b = st.columns(2, vertical_alignment="bottom")
        azioni = ["RIDUCI", "MANTIENI", "AUMENTA", "SOSPENDI", "ALLUNGA INTERVALLO", "ACCORCIA INTERVALLO",
                  "DOSE AGGIUNTIVA"]
        azione = a.selectbox("Azione (confermare o modificare)", azioni,
                             index=azioni.index(val['azione']) if val['azione'] in azioni else 1, key=_k(f'azione_{firma}'))
        # la dose proposta segue l'azione scelta: se l'operatore cambia azione,
        # non deve restare la dose calcolata per l'azione precedente
        if azione == val['azione']:
            nd_def = nuova_dose or dose_die
        elif azione in ('AUMENTA', 'RIDUCI') and dose_die:
            nd_def = rules.arrotonda_dose(dose_die * (1.25 if azione == 'AUMENTA' else 0.75))
        elif azione == 'SOSPENDI':
            nd_def = None
        elif azione == 'ACCORCIA INTERVALLO' and dose_die and tau and tau_n and tau > tau_n:
            nd_def = dose_die * tau / tau_n
        else:
            nd_def = dose_die
        nd = b.number_input(f"Nuova dose giornaliera ({unita_dose}/die)", 0.0, 100000.0,
                            value=float(nd_def) if nd_def else None,
                            step=0.5 if unita_dose == "MUI" else 50.0, key=_k(f'nuova_{firma}_{azione}'))
        primo = None
        if rules.chiede_primo_controllo(ag, eta):
            # proposta iniziale: è il primo se lo storico non ha consulenze; poi decide l'operatore
            st.session_state.setdefault(_k('primo'), not sto.get('monitoraggi'))
            primo = st.checkbox("Primo controllo TDM di questa terapia", key=_k('primo'),
                                help="Livello basso: ricontrollo a 24 ore al primo controllo, a 48 ore ai "
                                     "successivi.")
        tim_def, tim_assunto = rules.ricontrollo(ag, eta, val['azione'], bool(val.get('tox')), aki, primo is not False)
        ricontrollo = st.text_input("Ricontrollo", value=tim_def, key=_k(f'ricontrollo_{tim_def}'),
                                    help=ag.get('tim_it') or ag['tim'])
        if ricontrollo != tim_def:
            tim_assunto = None
        elif tim_assunto:
            st.caption(tim_assunto.capitalize() + ".")
        regime_txt = st.text_input("Nuovo regime (testo libero, facoltativo)",
                                   value=_regime_default(nd, modalita, tau, unita_dose, azione, tau_n),
                                   key=_k(f'regime_{firma}_{azione}_{nd}'))
        commento = st.text_area("Commento (modificabile)", height=120,
                                value=_commento(val, azione, nome, regime_txt, rene_txt, regola, sede, etich),
                                key=_k(f'commento_{firma}_{azione}_{nd}_{regime_txt}'))

    # Il tetto non vincola la dose: avvisa che si esce dalla scheda tecnica. Finché l'avviso non è
    # spuntato il referto non si vede, così non può essere ignorato (scelta di Marcello del 30/12/2026).
    val['oltre_tetto'] = None
    if tetto_die and nd and nd > tetto_die * 1.001:
        azolo = models.AZOLI_OLTRE.get(models.TETTI_ID.get(fid, fid))
        val['oltre_tetto'] = (f"Fuori scheda tecnica: la dose scelta, {ui.n(nd, 0)} {unita_dose}/die"
                              + (f" ({ui.n(nd / peso, 1)} {unita_dose}/kg/die)" if peso else "")
                              + f", supera la dose massima delle schede PIGATO, {ui.n(tetto_die, 0)} "
                              f"{unita_dose}/die. Procedere è una scelta di chi compila il referto"
                              + (f". {azolo}" if azolo else ""))
        st.warning(val['oltre_tetto'] + ".")
        f_ok = hashlib.md5(f"{fid}{nd}{tetto_die}".encode()).hexdigest()[:10]
        if not st.checkbox("Ho letto l'avviso e procedo", key=_k(f'ok_tetto_{f_ok}')):
            st.info("Referto disponibile dopo la conferma di lettura dell'avviso.")
            return
    avv = rules.avvertenze(ag, azione, bool(val.get('tox')), aki, albumina,
                           fauc_mic=val.get('r_plasma') if tipo == 'fauc' else None, gruppo=gruppo)
    for x in avv:
        st.warning(x[0].upper() + x[1:] + ".")
    bib = rules.bibliografia(fid, tipo, ag, empirica=empirica and gruppo != "—", avvertenze=avv)
    con_bib = st.checkbox("Aggiungi la bibliografia al referto", value=True, key=_k('bibliografia'),
                          disabled=not bib, help="Fonti delle regole applicate (ECPA, linee guida, EUCAST).")
    referto = _componi_referto(nome, etich, sede, patogeno, azione, regola, lv, modalita, dose_die, unita_dose,
                               carico, peso, eg, rrt, kp, val, mic, mic_le, empirica, commento, ricontrollo, pen_mol, eta,
                               bibliografia=bib if con_bib else (), gruppo=gruppo, BP=BP,
                               avvertenze=avv, tim_assunto=tim_assunto)
    st.markdown("### Referto")
    st.code(referto, language='text', wrap_lines=True)
    st.download_button("Scarica il referto (.txt)", data=referto.encode('utf-8'),
                       file_name=f"Referto_TDM_{nome.replace(' ', '_').replace('/', '-')}_{codice}_{date.today():%Y%m%d}.txt",
                       mime="text/plain", key=_k('dl_txt'))

    reg_key = _k(f'registrato_{firma}_{azione}')
    if st.session_state.get(reg_key):
        st.success("Consulenza registrata. Storico JSON da scaricare.")
    elif st.button("Registra", type="primary", width="stretch", key=_k('registra')):
        sto['monitoraggi'].append({
            'data_val': datetime.now().strftime('%Y-%m-%d %H:%M'), 'farmaco': nome, 'id_farmaco': fid,
            'eta_giorni': gg, 'peso': peso, 'altezza': altezza, 'creatinina': crea, 'eg_sett': eg_sett,
            'cistatina': cys, 'muscolo_ridotto': bool(musc), 'glucocorticoidi': bool(ster),
            'egfr_valore': eg['valore'] if eg else None, 'egfr_formula': eg.get('etichetta') if eg else None,
            'albumina': albumina, 'aki_sepsi_48h': aki, 'primo_controllo': primo,
            'rrt': rrt, 'modalita': modalita, 'dose_die': dose_die, 'dose_somministrazione': dose_som,
            'intervallo_h': tau, 'infusione_h': tinf, 'carico': carico,
            'livelli': lv.get('registro', []), 'sede': sede, 'kp': kp, 'gruppo': gruppo, 'patogeno': patogeno,
            'empirica': empirica, 'mic': mic, 'mic_le': mic_le,
            'rapporto_plasma': val.get('r_plasma'), 'rapporto_sito': val.get('r_sito'),
            'azione_proposta': val['azione'], 'azione': azione, 'nuova_dose_die': nd,
            'nuovo_regime': regime_txt, 'ricontrollo': ricontrollo, 'commento': commento, 'referto': referto,
        })
        st.session_state[reg_key] = True
        st.rerun()

    mon = sto.get('monitoraggi', [])
    with st.expander(f"Consulenze registrate — {nome} ({len(mon)})"):
        for i, r in enumerate(mon):
            st.markdown(f"**#{i} · {r.get('data_val')} · {r.get('azione')}**")
            st.code(r.get('referto', ''), language='text', wrap_lines=True)
        if mon:
            sel = st.selectbox("Rimuovi una consulenza", ["—"] + [f"#{i}" for i in range(len(mon))], key=_k('rm_sel'))
            if sel != "—" and st.button("Rimuovi", key=_k('rm')):
                mon.pop(int(sel[1:]))
                st.rerun()


# ------------------------------------------------------------------

def _tabella_livelli(chiave, etichetta, n_righe=1):
    df0 = pd.DataFrame([{"Data": date.today().strftime('%d/%m/%Y'), "Conc. (mg/L)": float('nan')}] * n_righe)
    df = st.data_editor(df0,
                        num_rows="dynamic", width="stretch", key=_k(chiave),
                        column_config={"Conc. (mg/L)": st.column_config.NumberColumn(format="%.2f", min_value=0.0)})
    out = []
    for _, r in df.iterrows():
        try:
            c = float(r.get("Conc. (mg/L)"))
        except (TypeError, ValueError):
            continue
        if math.isnan(c):
            continue
        out.append({'data': str(r.get("Data") or ""), 'conc': c})
    if etichetta:
        st.caption(etichetta)
    return out


def _firma_widget(*dati):
    """
    Firma dei dati che entra nelle chiavi dei widget di azione, dose, regime e commento. Un dato
    clinico nuovo deve cambiarla: altrimenti Streamlit tiene il valore già in sessione e ignora il
    nuovo default calcolato. Perciò i chiamanti le passano tutto quello da cui quei default sono
    calcolati — la valutazione intera (che porta anche concentrazione libera, albumina usata e
    tossicità), l'intervallo e l'intervallo accorciato del regime, l'unità di dose, il testo renale
    e il farmaco del commento. Prima comprendeva solo azione, percentuale e nuova dose, quindi un
    cambio di intervallo o di funzione renale lasciava in pagina il regime e il commento calcolati
    sui valori precedenti.
    """
    return hashlib.md5(json.dumps(list(dati), sort_keys=True,
                                  default=str).encode()).hexdigest()[:8]


def _plausibilita(lv, fid, dose_die, tau, tinf, peso, eta, altezza, sesso, eg, rrt, continua,
                  unita_dose, eg_sett=None):
    """
    Avvisi sulle concentrazioni che quella dose non può dare, confrontandole con la concentrazione
    attesa a un compartimento dalla clearance e dal volume della scheda tecnica (models.PK_ATTESA),
    fatti variare dei fattori dichiarati. Restituisce (avvisi, riga dichiarativa).
    """
    if unita_dose != 'mg':          # colistimetato in MUI: la scheda non dà un atteso in MUI
        return [], None
    # eg_sett entra nella maturazione renale: senza, un pretermine verrebbe trattato come nato a
    # 40 settimane e l'eGFR atteso sarebbe sovrastimato, quindi la clearance attesa sottostimata.
    atteso_eta = renal.egfr_atteso_eta(int(eta * 365.25), eg_sett, peso=peso, altezza=altezza,
                                       sesso=sesso) if eta is not None else None
    if eta is not None and eta >= 18:
        atteso_eta = atteso_eta or 100.0
    egfr = eg['valore'] if eg else None
    cl, v, fonte, calcolo = models.pk_attesa(fid, peso, eta, egfr, atteso_eta, rrt=rrt)
    if cl is None:
        return [], None
    # Clearance renale aumentata: il fattore renale di pk_attesa è limitato a 1, quindi un filtrato
    # sopra l'atteso non alza la clearance attesa e una concentrazione davvero bassa risulta
    # "fuori da quanto la dose può dare". Con una quota renale alta è una causa da citare accanto
    # all'errore di prelievo o di laboratorio.
    fe = (models.PK_ATTESA.get(fid) or {}).get('fe') or 0.0
    arc = fe >= 0.8 and egfr is not None and atteso_eta and egfr > atteso_eta * 1.3
    # Maturazione renale non applicata: sotto i 18 anni, senza cl_ped, la clearance viene scalata
    # dall'adulto con l'allometria; senza filtrato o senza eGFR atteso il fattore renale non entra
    # affatto, e nel neonato è proprio quello che tiene conto della maturazione.
    neonatale = (eta is not None and eta < 1.0 and fe > 0.0
                 and (egfr is None or not atteso_eta)
                 and not (models.PK_ATTESA.get(fid) or {}).get('cl_ped'))
    # Con un'emivita lunga lo stato stazionario arriva dopo giorni, quindi una concentrazione più
    # bassa dell'attesa è normale nei primi controlli: resta il solo limite superiore, perché
    # accumulare oltre l'equilibrio non è possibile. La soglia è l'emivita che porta all'equilibrio
    # entro due giorni (quattro emivite in 48 ore).
    t_mezzo = math.log(2) * v / cl if (v and cl) else None
    solo_alto = t_mezzo is None or t_mezzo > 12.0
    riga = (f"Clearance attesa per questo paziente: {ui.n(cl, 2)} L/h"
            + (f", volume {ui.n(v, 1)} L" if v else "") + f" — {fonte}"
            + (f" ({calcolo})" if calcolo else ""))
    avvisi = []
    for conc, momento, etichetta in ((lv.get('conc') if continua else None, 'css', "La Css"),
                                     (None if continua else lv.get('conc'), 'valle', "La valle"),
                                     (lv.get('picco'), 'picco', "Il picco"),
                                     (lv.get('valle'), 'valle', "La valle")):
        if not conc or conc <= 0:
            continue
        fin = models.concentrazione_attesa(cl, v, dose_die, tau, tinf, continua, momento)
        if not fin:
            continue
        if conc > fin[1] or (conc < fin[0] and not solo_alto):
            avvisi.append(f"{etichetta} misurata, {ui.n(conc, 2)} mg/L, fuori dall'intervallo compatibile con "
                          "la dose. Con clearance e volume della scheda tecnica variati di "
                          f"{ui.n(models.FATTORE_CL, 0)} volte, l'intervallo possibile è "
                          + (f"fino a {ui.n(fin[1], 1)} mg/L" if solo_alto else
                             f"{ui.n(fin[0], 2)}-{ui.n(fin[1], 1)} mg/L")
                          + ". Controllare dose, orari, sede del prelievo e valore del laboratorio"
                          + (f". Quota renale {ui.n(fe * 100, 0)}%, filtrato {ui.n(egfr, 0)} contro "
                             f"{ui.n(atteso_eta, 0)} mL/min/1,73 m² attesi per l'età: con clearance renale "
                             "aumentata una concentrazione bassa può essere reale. La clearance attesa è "
                             "limitata al valore fisiologico" if (arc and conc < fin[0]) else ""))
    if neonatale and avvisi:
        avvisi.append("Clearance attesa non corretta per la maturazione renale: filtrato, o dati per il "
                      "filtrato atteso per l'età, non disponibili. Applicata la clearance dell'adulto scalata "
                      "sul peso; sotto l'anno di vita è la correzione di maggior peso")
    return avvisi, riga


def _avvisa_coerenza(lv):
    """
    Avviso sui livelli che non possono venire tutti dallo stesso intervallo, con la casella di spunta
    che sblocca la valutazione (stessa forma degli avvisi della TDM bayesiana, scelta di Marcello del
    30/12/2026). L'esito sta in lv['coerenza_ok'].
    """
    avvisi = lv.get('coerenza') or []
    lv['coerenza_ok'] = True
    for i, a in enumerate(avvisi):
        st.warning("Livelli incoerenti fra loro: " + a + ".")
        f = hashlib.md5(a.encode()).hexdigest()[:10]
        if not st.checkbox("Ho letto l'avviso e procedo", key=_k(f'ok_coer_{i}_{f}')):
            lv['coerenza_ok'] = False


def _input_livelli(tipo, regola, modalita, tau, tinf, nome):
    lv = {'registro': []}
    with st.container(border=True):
        if tipo in ('css', 'info'):
            lab = "Css" if modalita == "Infusione continua" else "Cmin (valle)"
            st.markdown(f"**{regola['analita'].capitalize()} — {lab}**")
            righe = _tabella_livelli('liv_primo', "Una riga per prelievo. Valutazione sull'ultimo prelievo; "
                                                  "tutti i valori sono riportati nel referto.")
            lv.update(tipo_livello=lab, serie=righe, conc=righe[-1]['conc'] if righe else None)
            lv['registro'] += [{'analita': regola['analita'], 'tipo': lab, **x} for x in righe]
            if regola.get('comp'):
                cmp = regola['comp']
                cc = st.number_input(f"{cmp['nome'].capitalize()} (mg/L, facoltativo)", 0.0, 1000.0, value=None,
                                     step=0.1, key=_k('comp'))
                lv['comp'] = cc
                if cc is not None:
                    lv['registro'].append({'analita': cmp['nome'], 'tipo': lab, 'conc': cc})
        elif tipo == 'range':
            lab = regola.get('livello', 'Cmin')
            st.markdown(f"**{regola['analita'].capitalize()} — {lab}**")
            righe = _tabella_livelli('liv_primo', "Valutazione sull'ultimo prelievo.")
            lv.update(tipo_livello=lab, serie=righe, conc=righe[-1]['conc'] if righe else None)
            lv['registro'] += [{'analita': regola['analita'], 'tipo': lab, **x} for x in righe]
        elif tipo in ('auc', 'fq', 'fauc'):
            opz = ["Infusione continua (Css)", "Due livelli (picco e valle)"] if tipo != 'fq' else \
                ["Due livelli (picco e valle)", "Solo picco", "Solo valle"]
            if tipo == 'auc':
                opz.append("Solo valle")
            mod = st.radio("Livelli disponibili", opz, horizontal=True,
                           index=0 if (modalita == "Infusione continua" or tipo == 'fq') else 1, key=_k('mod_liv'))
            lv['mod'] = mod
            if mod.startswith("Infusione continua"):
                css = st.number_input("Css (mg/L)", 0.0, 1000.0, value=None, step=0.1, key=_k('css'))
                lv.update(conc=css, tipo_livello='Css', auc=css * 24 if css is not None else None)
                if css is not None:
                    lv['registro'].append({'analita': regola['analita'], 'tipo': 'Css', 'conc': css})
            else:
                a, b, c, d = st.columns(4, vertical_alignment="bottom")
                picco = t1 = valle = t2 = None
                if mod != "Solo valle":
                    picco = a.number_input("Picco (mg/L)", 0.0, 1000.0, value=None, step=0.1, key=_k('picco'))
                    t1 = b.number_input("Ora del picco (h dall'inizio dose)", 0.0, 168.0, value=float(tinf + 0.5), step=0.25,
                                        key=_k('t1'))
                if mod != "Solo picco":
                    valle = c.number_input("Valle (mg/L)", 0.0, 1000.0, value=None, step=0.1, key=_k('valle'))
                    t2 = d.number_input("Ora della valle (h dall'inizio dose)", 0.0, 168.0, value=float(max(tau - 0.5, 0.5)),
                                        step=0.25, key=_k('t2'))
                lv.update(picco=picco, t1=t1, valle=valle, t2=t2, tau=tau, tinf=tinf)
                lv['coerenza'] = rules.coerenza_due_livelli(picco, t1, valle, t2, tau, tinf)
                if picco and valle and t2 > t1:
                    r = rules.auc_da_due_livelli(picco, t1, valle, t2, tau, tinf)
                    if r:
                        lv.update(auc=r[0], cmax_est=r[1], cmin_est=r[2], ke=r[3])
                        st.caption(f"AUC24 {ui.n(r[0], 0)} mg·h/L; Cmax a fine infusione {ui.n(r[1], 1)}, "
                                   f"Cmin a fine intervallo {ui.n(r[2], 2)} mg/L; t½ {ui.n(math.log(2) / r[3], 1)} h "
                                   "(Sawchuk-Zaske, 1 compartimento).")
                _avvisa_coerenza(lv)
                for x, tl in ((picco, 'picco'), (valle, 'valle')):
                    if x is not None:
                        lv['registro'].append({'analita': regola['analita'], 'tipo': tl, 'conc': x})
        elif tipo == 'amino':
            st.caption("Livello singolo random (es. a 10 h): stima di clearance, dose e intervallo per "
                       f"{nome.lower()} nel modulo TDM bayesiana.")
            a, b = st.columns(2, vertical_alignment="bottom")
            picco = a.number_input("Picco 30 min dopo fine infusione (mg/L)", 0.0, 300.0, value=None, step=0.1,
                                   key=_k('picco'))
            valle = b.number_input("Valle prima della dose (mg/L)", 0.0, 100.0, value=None, step=0.1, key=_k('valle'))
            lv.update(picco=picco, valle=valle)
            # i due campi dichiarano già i loro istanti: picco 30 min dopo la fine dell'infusione,
            # valle prima della dose successiva, cioè a fine intervallo
            lv['coerenza'] = rules.coerenza_due_livelli(picco, tinf + 0.5, valle, tau, tau, tinf)
            _avvisa_coerenza(lv)
            for x, tl in ((picco, 'picco'), (valle, 'valle')):
                if x is not None:
                    lv['registro'].append({'analita': regola['analita'], 'tipo': tl, 'conc': x})
        elif tipo == 'smx':
            a, b = st.columns(2, vertical_alignment="bottom")
            tmp = a.number_input("Trimetoprim, picco (mg/L)", 0.0, 100.0, value=None, step=0.1, key=_k('tmp'))
            smx = b.number_input("Sulfametossazolo, picco (mg/L)", 0.0, 1000.0, value=None, step=1.0, key=_k('smx'))
            lv.update(tmp=tmp, smx=smx)
            for x, tl in ((tmp, 'trimetoprim'), (smx, 'sulfametossazolo')):
                if x is not None:
                    lv['registro'].append({'analita': tl, 'tipo': 'picco', 'conc': x})
    return lv


# Che cosa rapporta il Kp della fonte: il referto moltiplica la concentrazione totale per il Kp e
# per la frazione libera, quindi un Kp libero/libero è già il rapporto fra le quote libere.
BASE_KP = {'total': "concentrazione totale nel sito su totale nel plasma",
           'free': "quota libera nel sito su quota libera nel plasma",
           'urinary': "indice urinario direzionale, non un rapporto tissutale"}

# Matrice del sito: in liquor, ELF e dialisato le proteine sono trascurabili e la concentrazione
# misurata è già tutta libera. Per queste voci il Kp è totale/totale ma la quota libera al sito
# non si ottiene moltiplicando di nuovo per la frazione libera del plasma, che la sottostimerebbe
# di 1/fu. Nelle voci da omogenato di tessuto la correzione resta, perché l'omogenato contiene
# anche il farmaco legato e il sangue residuo.
MATRICE_LIBERA = 'fluido'


def _penetrazione(pen_mol, sede, eta, PEN):
    if not pen_mol:
        return None, "Nessun dato di penetrazione disponibile per la molecola.", None, False
    s = pen_mol['sites'].get(sede)
    if not s or (not s.get('kp') and not s.get('ped_kp')):
        if not s:
            return None, "Nessun dato di penetrazione per questa sede.", None, False
        # la voce senza Kp può dire perché il dato manca: è il caso in cui serve di più
        q = PEN['quality_it'].get(s.get('q'), s.get('q'))
        ped = eta is not None and eta < 18 and s.get('ped_text_it')
        testo = (s.get('ped_text_it') if ped else s.get('text_it')) or ''
        return None, f"Nessun dato di penetrazione per questa sede (evidenza: {q}). " + testo, None, False
    ped = eta is not None and eta < 18 and s.get('ped_kp')
    kpd = s['ped_kp'] if ped else s['kp']
    q = PEN['quality_it'].get(s.get('q'), s.get('q'))
    fonte = "pediatrica" if ped else "adulto"
    base = BASE_KP.get(kpd.get('basis'), kpd.get('basis'))
    fluido = kpd.get('matrice') == MATRICE_LIBERA
    if fluido:
        base += ", misurata in un liquido privo di proteine (già tutta libera)"
    info = (f"Kp tipico {ui.n(kpd['typ'], 2)} (intervallo {ui.n(kpd['min'], 2)}–{ui.n(kpd['max'], 2)}; base "
            f"{base}; dato {fonte}; evidenza: {q}). "
            + ((s.get('ped_text_it') if ped else s.get('text_it')) or ''))
    return float(kpd['typ']), info, kpd.get('basis'), fluido


def _conc_sito(c_totale, c_libera, kp, kp_libero, kp_fluido):
    """Concentrazione al sito e se è già la quota libera.

    Fuori dal ramo css la regola del farmaco spesso non porta una frazione libera, perché il suo
    target è sulla concentrazione totale: lì `c_libera` si ricava dalla frazione libera del
    dataset delle penetrazioni, che è quella con cui sono espressi i Kp.

    - Kp libero/libero: si moltiplica la quota libera del plasma.
    - Kp totale/totale misurato in un liquido privo di proteine: la concentrazione al sito è
      totale, ma coincide con la quota libera, quindi non si moltiplica per la frazione libera.
    - Kp totale/totale da omogenato: concentrazione totale al sito, la quota libera si ricava
      applicando la frazione libera del plasma.
    """
    if kp_libero:
        return c_libera * kp, True
    return c_totale * kp, bool(kp_fluido)


def _valuta(tipo, regola, lv, mic, kp, sede, dose_die, BP, gruppo, fid, eta=None, albumina=None,
            kp_libero=False, kp_fluido=False, fu_pen=None, fibrosi=False):
    v = {'azione': 'MANTIENI', 'pct': 0, 'righe': [], 'tox': None}
    urinario = sede == 'urine'
    pediatrico = eta is not None and eta < 18
    if tipo in ('css', 'info'):
        c = lv.get('conc')
        if c is None or not mic:
            return {'errore': "Livello e MIC obbligatori per la valutazione."}
        fu = regola.get('fu')
        if regola.get('fu_sat'):
            # legame saturabile: la frazione libera non è una percentuale fissa (rules.LEGAME)
            c_rif, fu, alb_usata, alb_assunta = rules.concentrazione_libera(c, albumina, regola['fu_sat'])
            v.update(c_libera=c_rif, albumina=alb_usata, albumina_assunta=alb_assunta, legame=regola['fu_sat'])
        else:
            c_rif = c * fu if fu else c
            if fu:
                v['c_libera'] = c_rif
        v['fu'] = fu
        v['r_plasma'] = c_rif / mic
        if kp is not None:
            v['c_sito'], libero = _conc_sito(c, c_rif, kp, kp_libero, kp_fluido)
            v['r_sito'] = v['c_sito'] / mic if libero else v['c_sito'] * (fu or 1) / mic
            if libero:
                v['sito_libero'] = True
                v['sito_fluido'] = bool(kp_fluido) and not kp_libero
        rif = min(v['r_plasma'], v['r_sito']) if v.get('r_sito') is not None else v['r_plasma']
        v['r_decisione'] = rif
        v['base'] = 'sito' if (v.get('r_sito') is not None and v['r_sito'] < v['r_plasma']) else 'plasma'
        if tipo == 'css':
            v['azione'], v['pct'] = rules.classifica_fasce(rif, rules.FASCE_CSS)
        else:
            v['azione'], v['pct'] = 'MANTIENI', 0
            v['righe'].append(regola.get('nota', ''))
        continua = lv.get('tipo_livello') == 'Css'
        soglia = regola.get('tox_css') if (continua and regola.get('tox_css')) else regola.get('tox')
        if soglia and c > soglia:
            v['tox'] = (f"{regola['analita']} {ui.n(c, 1)} mg/L oltre la soglia di {regola.get('tox_txt', 'neurotossicità')} "
                        f"di {ui.n(soglia, 1)} mg/L")
            if v['azione'] not in ('RIDUCI',):
                v['azione'], v['pct'] = 'RIDUCI', -25
        if regola.get('tox_nota'):
            v['righe'].append(regola['tox_nota'])
        cmp_r = regola.get('comp')
        if cmp_r and lv.get('comp') is not None:
            ct = cmp_r['CT']
            c_cmp = lv['comp'] * cmp_r.get('fu', 1)
            v['comp'] = (cmp_r['nome'], lv['comp'], ct, c_cmp / ct)
            # Gatti 2025: con target congiunto l'inibitore sotto la CT fa aumentare la dose del 25%
            congiunto = cmp_r.get('congiunto')
            if congiunto is True or (isinstance(congiunto, tuple) and gruppo in congiunto):
                if c_cmp / ct < 1 and v['azione'] == 'MANTIENI':
                    v['azione'], v['pct'] = 'AUMENTA', 25
                    v['righe'].append(f"Target congiunto: {cmp_r['nome']} sotto la concentrazione soglia di "
                                      f"{ui.n(ct, 0)} mg/L.")
        if urinario and v.get('r_sito') is not None:
            v['righe'].append("Valore urinario: indice direzionale, non rapporto tissutale. Decisione sul "
                              "rapporto più basso, quello plasmatico.")
    elif tipo == 'range':
        c = lv.get('conc')
        if c is None:
            return {'errore': "Livello obbligatorio per la valutazione."}
        v['azione'], v['pct'] = rules.classifica_fasce(
            c, regola['fasce'], target_incluso=regola.get('target_incluso', True))
        v['c'] = c
        if mic:
            v['r_plasma'] = c / mic
            if kp is not None:
                v['c_sito'], libero = _conc_sito(c, c * (regola.get('fu') or fu_pen or 1), kp, kp_libero, kp_fluido)
                v['r_sito'] = v['c_sito'] / mic
                v['sito_libero'] = libero
                v['sito_fluido'] = bool(kp_fluido) and not kp_libero
        if fid == 'dalbavancin' and c < regola['target'][0]:
            v['azione'], v['pct'] = 'DOSE AGGIUNTIVA', 0
        if regola.get('tox') and c > regola['tox']:
            v['tox'] = f"{ui.n(c, 2)} mg/L oltre la soglia di {ui.n(regola['tox'], 2)} mg/L ({regola.get('tox_txt', '')})"
    elif tipo == 'auc':
        auc = lv.get('auc')
        if auc is None:
            valle = lv.get('valle') or lv.get('conc')
            if valle is None:
                return {'errore': "Css, oppure picco e valle, obbligatori per la valutazione."}
            v['c'] = valle
            soglia_valle = rules.valle_tossica(regola, pediatrico)
            if soglia_valle and valle >= soglia_valle:
                v['tox'] = f"valle {ui.n(valle, 1)} mg/L ≥ {ui.n(soglia_valle, 1)} mg/L"
                v['azione'], v['pct'] = 'RIDUCI', -25
            v['righe'].append("Valutazione di efficacia non possibile senza AUC: necessario un picco, oppure "
                              "il modulo TDM bayesiana.")
        else:
            if not mic:
                return {'errore': "MIC obbligatoria per la valutazione."}
            v['auc'] = auc
            v['r_plasma'] = auc / mic
            lo, hi = regola['auc']
            # L'aggiustamento si fa sull'AUC24 assoluta: il limite superiore è una soglia di tossicità
            # (vancomicina 600, daptomicina 939) e non si scala con la MIC.
            rif, lab = auc, 'AUC24'
            mic_min = regola.get('auc_mic_min')
            if mic_min and auc / mic < mic_min:
                # daptomicina: sotto il rapporto minimo si sale fino all'AUC che lo raggiunge, entro la soglia
                obiettivo = min(mic_min * mic, hi)
                v['azione'], v['pct'] = 'AUMENTA', round(obiettivo / auc * 100 - 100)
                v['righe'].append(f"AUC24/MIC {_fmt_ratio(auc / mic)} sotto il target di {mic_min}: "
                                  f"necessaria un'AUC24 di {ui.n(mic_min * mic, 0)} mg·h/L"
                                  + (f", oltre la soglia di tossicità di {ui.n(hi, 0)} mg·h/L"
                                     if mic_min * mic > hi else "") + ".")
            elif rif < lo:
                v['azione'], v['pct'] = 'AUMENTA', round((lo + hi) / 2 / rif * 100 - 100)
            elif rif > hi:
                v['azione'], v['pct'] = 'RIDUCI', round((lo + hi) / 2 / rif * 100 - 100)
            if mic_min is None and mic != 1:
                v['righe'].append(f"Target di {lab} 400–600 mg·h/L mantenuto con MIC {ui.n(mic, 3)} mg/L: la dose non "
                                  "si riduce sotto la MIC di 1 e a MIC 2 l'esposizione necessaria supererebbe la "
                                  "soglia di tossicità (Rybak 2020; Matsumoto 2022).")
            if kp is not None and lv.get('conc') is not None:
                v['c_sito'], libero = _conc_sito(lv['conc'], lv['conc'] * (regola.get('fu') or fu_pen or 1),
                                                 kp, kp_libero, kp_fluido)
                v['r_sito'] = v['c_sito'] / mic
                v['sito_libero'] = libero
                v['sito_fluido'] = bool(kp_fluido) and not kp_libero
            # in infusione continua la Css non è una valle: la tossicità si giudica sull'AUC
            continua = str(lv.get('mod', '')).startswith("Infusione continua")
            cmin = None if continua else (lv.get('cmin_est') if lv.get('cmin_est') is not None
                                          else (lv.get('valle') or lv.get('conc')))
            soglia_valle = rules.valle_tossica(regola, pediatrico)
            if soglia_valle and cmin is not None and cmin >= soglia_valle:
                v['tox'] = f"Cmin {ui.n(cmin, 1)} mg/L ≥ {ui.n(soglia_valle, 1)} mg/L"
                if v['azione'] != 'RIDUCI':
                    v['azione'], v['pct'] = 'RIDUCI', -25
            if regola.get('tox_auc') and auc > regola['tox_auc']:
                t_auc = f"AUC24 {ui.n(auc, 0)} mg·h/L > {ui.n(regola['tox_auc'], 0)} mg·h/L ({regola.get('tox_txt', '')})"
                v['tox'] = f"{v['tox']}; {t_auc}" if v.get('tox') else t_auc
                if v['azione'] == 'MANTIENI':
                    v['azione'], v['pct'] = 'RIDUCI', -25
                elif v['azione'] == 'AUMENTA':
                    v['azione'], v['pct'] = 'MANTIENI', 0
                    v['righe'].append("Conflitto: l'AUC/MIC è sotto target ma l'AUC24 assoluta supera la soglia di "
                                      "tossicità; valutare caso per caso prima di aumentare la dose.")
            if regola.get('tox_nota'):
                v['righe'].append(regola['tox_nota'])
    elif tipo == 'amino':
        pc, vl = lv.get('picco'), lv.get('valle')
        if pc is None and vl is None:
            return {'errore': "Picco o valle obbligatori per la valutazione. In alternativa, modulo TDM "
                              "bayesiana."}
        picco_fc = models.AMINO_PICCO_FC.get(models.TETTI_ID.get(fid, fid)) if fibrosi else None
        if pc is not None and picco_fc:
            # il picco assoluto prevale sul limite di 12 volte la MIC, che con MIC basse farebbe ridurre
            # una dose in target
            if mic:
                v['r_plasma'] = pc / mic
            v['picco_fc'] = (pc, *picco_fc)
            minimo = max(picco_fc[0], regola['picco_mic'] * (mic or 0))
            if pc < minimo:
                v['azione'], v['pct'] = 'AUMENTA', 25
            elif pc > max(picco_fc[1], 12 * (mic or 0)):
                v['azione'], v['pct'] = 'RIDUCI', -25
        elif pc is not None and mic:
            v['r_plasma'] = pc / mic
            if v['r_plasma'] < regola['picco_mic']:
                v['azione'], v['pct'] = 'AUMENTA', 25
            elif v['r_plasma'] > 12:
                v['azione'], v['pct'] = 'RIDUCI', -25
        if vl is not None and vl > regola['valle_max']:
            v['azione'], v['pct'] = 'ALLUNGA INTERVALLO', 0
            v['tox'] = (f"valle {ui.n(vl, 2)} mg/L > {ui.n(regola['valle_max'], 1)} mg/L"
                        + (" (soglia di nefrotossicità)" if vl > regola['valle_tox'] else ""))
    elif tipo == 'fq':
        pc = lv.get('picco')
        vl = lv.get('valle')
        if pc is None and vl is None:
            return {'errore': "Almeno un livello obbligatorio per la valutazione."}
        if pc is not None and mic:
            v['r_plasma'] = pc / mic
            if v['r_plasma'] < regola['cmax_mic']:
                v['azione'], v['pct'] = 'AUMENTA', 25
            if kp is not None:
                v['c_sito'], libero = _conc_sito(pc, pc * (regola.get('fu') or fu_pen or 1), kp, kp_libero, kp_fluido)
                v['r_sito'] = v['c_sito'] / mic
                v['sito_libero'] = libero
                v['sito_fluido'] = bool(kp_fluido) and not kp_libero
        if lv.get('auc') and mic:
            v['auc'] = lv['auc']
            v['righe'].append(f"AUC24/MIC {ui.n(lv['auc'] / mic, 0)} (target > {regola['auc_mic']}).")
        if vl is not None and vl > regola['valle_max']:
            v['tox'] = f"valle {ui.n(vl, 2)} mg/L > {ui.n(regola['valle_max'], 0)} mg/L"
            v['azione'], v['pct'] = ('ALLUNGA INTERVALLO', 0) if fid == 'levofloxacin' else ('RIDUCI', -25)
    elif tipo == 'fauc':
        auc = lv.get('auc')
        if auc is None or not mic:
            return {'errore': "Css (o picco e valle) e MIC obbligatorie per la valutazione."}
        fauc_mic = auc * regola['fu'] / mic
        v['r_plasma'] = fauc_mic
        tgt = regola['target_per_gruppo'].get(gruppo)
        if tgt:
            if fauc_mic < tgt[0]:
                v['azione'], v['pct'] = 'AUMENTA', min(50, round(tgt[0] / fauc_mic * 100 - 100))
            v['righe'].append(f"fAUC24/MIC {ui.n(fauc_mic, 0)} (target {ui.n(tgt[0], 1)}"
                              + (f"–{ui.n(tgt[1], 0)}" if tgt[1] else "") + ").")
        else:
            v['righe'].append("Target fAUC/MIC definito solo per S. aureus, Enterobacterales e P. aeruginosa.")
    elif tipo == 'smx':
        tmp, smx = lv.get('tmp'), lv.get('smx')
        if tmp is None and smx is None:
            return {'errore': "Picco di trimetoprim o di sulfametossazolo obbligatorio per la valutazione."}
        tox = []
        low = []
        if tmp is not None:
            if tmp > regola['tmp'][1]:
                tox.append(f"trimetoprim {ui.n(tmp, 1)} > {regola['tmp'][1]} mg/L")
            elif tmp < regola['tmp'][0]:
                low.append(f"trimetoprim {ui.n(tmp, 1)} < {regola['tmp'][0]} mg/L")
        if smx is not None:
            if smx > regola['smx'][1]:
                tox.append(f"sulfametossazolo {ui.n(smx, 0)} > {regola['smx'][1]} mg/L")
            elif smx < regola['smx'][0]:
                low.append(f"sulfametossazolo {ui.n(smx, 0)} < {regola['smx'][0]} mg/L")
        if tox:
            v['tox'] = "; ".join(tox)
            v['azione'], v['pct'] = 'RIDUCI', -25
        elif low:
            v['azione'], v['pct'] = 'AUMENTA', 25
            v['righe'].append("Target PCP: " + "; ".join(low) + ".")
    if regola.get('nota'):
        v['righe'].append(regola['nota'])
    return v


def _mostra_valutazione(v, regola, regime=""):
    pct = f" {'+' if v['pct'] > 0 else '−'}{abs(v['pct'])}%" if v['pct'] not in (0, -100, None) else ""
    motivi = []
    if v.get('r_decisione') is not None and v.get('r_sito') is not None:
        motivi.append(f"Decisione sul rapporto più basso ({v['base']}): ×{_fmt_ratio(v['r_decisione'])} la MIC")
    if v.get('nota_interv'):
        motivi.append(v['nota_interv'].capitalize())
    if regola.get('nota', '').startswith('Gatti 2022'):
        motivi.append(regola['nota'])
    if v.get('tetto'):
        motivi.append(v['tetto'])
    ui.proposta(v['azione'] + pct, regime, motivi=motivi,
                allerte=(["Tossicità: " + v['tox']] if v.get('tox') else [])
                        + ([v['nota_tetto']] if v.get('nota_tetto') else []))
    voci = []
    if v.get('r_plasma') is not None:
        lab = {"auc": "AUC24/MIC", "fauc": "fAUC24/MIC", "amino": "Picco/MIC", "fq": "Cmax/MIC"}.get(
            regola['tipo'], "fC/MIC plasma (libera)" if v.get('fu') else "C/MIC plasma")
        voci.append({'k': lab, 'v': _fmt_ratio(v['r_plasma'])})
    if v.get('c_libera') is not None and regola.get('fu_sat'):
        voci.append({'k': "Concentrazione libera", 'v': ui.n(v['c_libera'], 2 if v['c_libera'] < 10 else 1),
                     'u': "mg/L"})
        voci.append({'k': "Frazione libera", 'v': ui.n(v['fu'] * 100, 0), 'u': "%"})
    if v.get('auc') is not None:
        voci.append({'k': "AUC24", 'v': ui.n(v['auc'], 0), 'u': "mg·h/L"})
    if v.get('c_sito') is not None:
        libero_sito = v.get('sito_libero')
        voci.append({'k': "Concentrazione libera al sito" if libero_sito else "Concentrazione al sito",
                     'v': ui.n(v['c_sito'], 1), 'u': "mg/L"})
        voci.append({'k': "fC sito/MIC" if libero_sito else "C sito/MIC", 'v': _fmt_ratio(v['r_sito'])})
    if voci:
        ui.schede(voci)
    if v.get('comp'):
        nome, c, ct, r = v['comp']
        (st.success if r >= 1 else st.warning)(f"{nome.capitalize()} {ui.n(c, 1)} mg/L: Css/CT {ui.n(r, 1)} (CT {ui.n(ct, 0)} mg/L).")
    for r in v['righe']:
        if r:
            st.caption(r)


def _regime_default(nd, modalita, tau, unita, azione, tau_nuovo=None):
    if azione in ('SOSPENDI',) or not nd:
        return ""
    if azione == 'ACCORCIA INTERVALLO' and tau_nuovo:
        tau = tau_nuovo
    if modalita == "Infusione continua":
        return f"{ui.n_semplice(nd, 0 if nd >= 10 else 1)} {unita}/die in infusione continua"
    if azione == 'ALLUNGA INTERVALLO' and tau:
        per = nd * tau / 24.0
        return f"{ui.n_semplice(rules.arrotonda_dose(per) if per >= 50 else per, 0)} {unita} ogni {ui.n(tau + 12, 0)} h"
    n_som = 24.0 / tau if tau else 1
    per = nd / n_som if n_som else nd
    return (f"{ui.n_semplice(rules.arrotonda_dose(per) if per >= 50 else per, 0 if per >= 10 else 1)} {unita} ogni "
            f"{ui.n(tau, 0)} h ({ui.n_semplice(nd, 0 if nd >= 10 else 1)} {unita}/die)")


def _commento(v, azione, nome, regime, rene, regola, sede, etich):
    r = v.get('r_decisione') or v.get('r_plasma')
    dove = "al sito di interesse" if v.get('base') == 'sito' else "plasmatica"
    rene_frase = f", considerata anche la {rene}," if rene else ""
    farm = nome.lower()
    if regola['tipo'] == 'auc' and v.get('auc') is not None:
        lo, hi = regola['auc']
        base = (f"AUC24 pari a {ui.n(v['auc'], 0)} mg·h/L (target {lo}–{hi} mg·h/L; AUC24/MIC "
                f"{_fmt_ratio(v['r_plasma'])})")
    elif regola['tipo'] == 'fauc' and v.get('r_plasma') is not None:
        base = f"fAUC24/MIC pari a {_fmt_ratio(v['r_plasma'])}"
    elif v.get('picco_fc'):
        pc, lo, hi = v['picco_fc']
        base = (f"Picco di {regola['analita']} pari a {ui.n(pc, 1)} mg/L (obiettivo in fibrosi cistica "
                f"{ui.n(lo, 0)}–{ui.n(hi, 0)} mg/L"
                + (f"; {_fmt_ratio(v['r_plasma'])} volte la MIC, obiettivo ≥ {regola['picco_mic']}"
                   if v.get('r_plasma') is not None else "") + ")")
    elif regola['tipo'] == 'amino' and v.get('r_plasma') is not None:
        base = f"Picco di {regola['analita']} pari a {_fmt_ratio(v['r_plasma'])} volte la MIC"
    elif regola['tipo'] == 'fq' and v.get('r_plasma') is not None:
        base = (f"Cmax di {regola['analita']} pari a {_fmt_ratio(v['r_plasma'])} volte la MIC "
                f"(target ≥ {regola['cmax_mic']})")
    elif regola['tipo'] in ('range',):
        base = f"Livelli di {regola['analita']} pari a {ui.n(v.get('c'), 2)} mg/L (target {ui.n(regola['target'][0], 2)}" + \
               (f"–{ui.n(regola['target'][1], 2)} mg/L)" if regola['target'][1] else " mg/L)")
    elif regola['tipo'] == 'info':
        base = (f"Livelli di {regola['analita']} pari a ×{_fmt_ratio(r)} la MIC ({dove}); per questo farmaco non "
                f"esiste una regola di aggiustamento validata sulle concentrazioni") if r is not None else \
               f"Livelli di {regola['analita']} valutati; nessuna regola di aggiustamento validata"
    elif r is not None:
        base = f"Livelli nel range {'elevato' if azione == 'RIDUCI' else 'basso' if azione == 'AUMENTA' else 'target'} di concentrazione {dove} (×{_fmt_ratio(r)} la MIC)"
    else:
        base = f"Livelli di {regola['analita']} valutati"
    if azione == 'RIDUCI':
        t = f"{base} per cui{rene_frase} è possibile ridurre {farm}" + (f" a {regime}." if regime else ".")
    elif azione == 'AUMENTA':
        t = f"{base} per cui{rene_frase} si consiglia di aumentare {farm}" + (f" a {regime}." if regime else ".")
    elif azione == 'SOSPENDI':
        t = f"{base}: si consiglia di sospendere {farm} e ricontrollare il livello prima di riprendere a dose ridotta."
    elif azione == 'ALLUNGA INTERVALLO':
        t = f"{base}: si consiglia di allungare l'intervallo tra le dosi" + (f" ({regime})." if regime else ".")
    elif azione == 'ACCORCIA INTERVALLO':
        t = (f"{base} per cui{rene_frase} si consiglia di accorciare l'intervallo tra le dosi di {farm}, "
             f"mantenendo la stessa dose per somministrazione" + (f" ({regime})." if regime else "."))
    elif azione == 'DOSE AGGIUNTIVA':
        t = f"{base}: si consiglia una dose aggiuntiva di {farm}" + (f" ({regime})." if regime else ".")
    else:
        t = f"{base}: si consiglia di mantenere la posologia in atto."
    if v.get('tox'):
        t += f" Attenzione: {v['tox']}."
    return t


TIPO_PROSA = {'Cmin (valle)': 'valle', 'Cmin': 'valle'}


def _componi_referto(nome, etich, sede, patogeno, azione, regola, lv, modalita, dose_die, unita, carico, peso,
                     eg, rrt, kp, v, mic, mic_le, empirica, commento, ricontrollo, pen_mol, eta, bibliografia=(),
                     gruppo="—", BP=None, avvertenze=(), tim_assunto=None):
    pediatrico = eta is not None and eta < 18
    sede_txt = etich[sede] if sede != 'sistemico' else "Sistemica"
    titolo = " — ".join(x for x in (nome.upper(), sede_txt, patogeno or None, azione) if x)
    # livelli
    reg = lv.get('registro', [])
    if reg:
        per_analita = {}
        for x in reg:
            per_analita.setdefault(x['analita'], []).append(
                f"{ui.n(x['conc'], 1 if x['conc'] >= 1 else 2)} mg/L"
                + (f" {TIPO_PROSA.get(x['tipo'], x['tipo'])}" if x.get('tipo') and x['tipo'] not in ('Css',) else "")
                + (f" del {x['data']}" if x.get('data') and sum(1 for y in reg if y['analita'] == x['analita']) > 1 else ""))
        visti = " e ".join(f"{a} ({', '.join(vv)})" for a, vv in per_analita.items())
        r1 = f"Visionati livelli di {visti}."
    else:
        r1 = "Livelli non inseriti."
    mod_txt = {"Infusione continua": "in infusione continua", "Infusione estesa": "in infusione estesa",
               "Intermittente": "in somministrazione intermittente"}[modalita]
    dec_die = 0 if (dose_die or 0) >= 10 else 1
    dec_kg = 0 if dose_die and peso and dose_die / peso >= 10 else (1 if dose_die and peso and dose_die / peso >= 1 else 2)
    terapia = (f"- Terapia in atto: {nome.lower()} {ui.n_semplice(dose_die, dec_die)} {unita}/die"
               + (f" (pari a circa {ui.n(dose_die / peso, dec_kg)} {unita}/kg/die)" if dose_die and peso else "")
               + f" {mod_txt}" + (" previa dose carico" if carico else "")) if dose_die else "- Terapia in atto: N/D"
    righe = [titolo, "", r1, terapia]
    if eg and eg.get('valore'):
        righe.append(f"- eGFR stimata: {ui.n(eg['valore'], 0)} mL/min/1,73 m² ({eg['etichetta']}"
                     + (f", cistatina C {ui.n(eg['cistatina'], 2)} mg/L" if eg['chiave'] in renal.CISTATINA else "")
                     + ")"
                     + ("; massa muscolare ridotta, creatinina non attendibile" if eg.get('muscolo_ridotto') else "")
                     + ("; in corso glucocorticoidi, possibile sottostima" if eg.get('glucocorticoidi')
                        and eg['chiave'] in renal.CISTATINA else "")
                     + (f"; {rrt}" if rrt != "Nessuna" else ""))
    elif rrt != "Nessuna":
        righe.append(f"- Depurazione extrarenale: {rrt}")
    if v.get('legame'):
        m = rules.LEGAME[v['legame']]
        righe.append(f"- Albumina: {ui.n(v['albumina'] / 10, 1)} g/dL ({ui.n(v['albumina'], 0)} g/L)"
                     + (" — valore non disponibile, assunta l'albumina di riferimento del modello"
                        if v.get('albumina_assunta') else ""))
        righe.append(f"- Concentrazione libera stimata: {ui.n(v['c_libera'], 2 if v['c_libera'] < 10 else 1)} "
                     f"mg/L (frazione libera {ui.n(v['fu'] * 100, 0)}%), calcolata dalla concentrazione totale "
                     f"misurata con legame proteico saturabile a un sito, {m['txt']}. La frazione libera "
                     "aumenta con la concentrazione totale e al ridursi dell'albumina.")
    elif v.get('c_libera') is not None and v.get('fu'):
        righe.append(f"- Concentrazione libera stimata: {ui.n(v['c_libera'], 2)} mg/L, con frazione libera "
                     f"fissa al {ui.n(v['fu'] * 100, 0)}%")
    if v.get('c_sito') is not None and sede != 'sistemico':
        if sede == 'urine':
            righe.append(f"- Concentrazione nel sito di interesse (urine, indice urinario ×{ui.n(kp, 0)}): "
                         f"oltre {ui.n_semplice(v['c_sito'], 0)} mg/L")
        else:
            ped = " (dato pediatrico)" if (eta is not None and eta < 18 and pen_mol and
                                           pen_mol['sites'].get(sede, {}).get('ped_kp')) else ""
            libero_sito = v.get('sito_libero')
            if v.get('sito_fluido'):
                # Kp totale/totale su un liquido privo di proteine: la concentrazione misurata
                # al sito è già tutta libera, quindi la percentuale resta riferita alla totale
                quota = " della concentrazione totale, in un liquido dove il farmaco è già libero"
            else:
                quota = " della quota libera" if libero_sito else ""
            righe.append(f"- Concentrazione{' libera' if libero_sito else ''} nel sito di interesse "
                         f"({SEDE_PROSA.get(sede, sede_txt.lower())}, penetrazione mediana "
                         f"{ui.n(kp * 100, 0)}%{quota}{ped}): stimata intorno a "
                         f"{ui.n(v['c_sito'], 1 if v['c_sito'] < 10 else 0)} mg/L")
    if v.get('auc') is not None:
        righe.append(f"- AUC24 stimata: {ui.n(v['auc'], 0)} mg·h/L")
    if v.get('comp'):
        nm, c, ct, r = v['comp']
        righe.append(f"- Livelli di {nm}: {'al di sopra' if r >= 1 else 'al di sotto'} del target di {ui.n(ct, 0)} mg/L")
    soglia_txt, _ = rules.soglia_tox(regola, modalita == "Infusione continua", pediatrico=pediatrico)
    assunto = rules.valori_assunti(regola)
    righe.append(f"- Soglia di tossicità: {soglia_txt}"
                 + (" — SUPERATA" if v.get('tox') else (" — non superata" if 'nessuna soglia' not in soglia_txt else "")))
    if v.get('tetto'):
        righe.append(f"- {v['tetto']}")
    if v.get('nota_tetto'):
        righe.append(f"- {v['nota_tetto']}")
    if v.get('oltre_tetto'):
        righe.append(f"- {v['oltre_tetto']}")
    for a in (lv.get('coerenza') or []):
        righe.append(f"- Livelli incoerenti fra loro: {a}")
    if lv.get('pk_attesa'):
        righe.append(f"- {lv['pk_attesa']}")
    for a in (lv.get('plausibilita') or []):
        righe.append(f"- Livello fuori da quanto la dose può dare: {a}")
    if assunto:
        righe.append(f"- Valore assunto: {assunto}")
    if tim_assunto:
        righe.append(f"- Valore assunto: {tim_assunto}")
    righe += [f"- Avvertenza: {x}" for x in avvertenze]
    if mic:
        righe.append(f"- MIC del patogeno di interesse: {'≤' if mic_le else ''}{ui.n(mic, 3)} mg/L"
                     + (f" ({patogeno})" if patogeno else "")
                     + (" — terapia empirica, breakpoint EUCAST v16.1" if empirica else ""))
        bpg = ((BP or {}).get('farmaci', {}).get(
            next((k for k, r in rules.REGOLE.items() if r is regola), ''), {}) or {}).get(gruppo, {})
        if empirica and bpg.get('ecoff') is not None and bpg.get('R') is None:
            righe.append(f"  Nessun breakpoint di MIC EUCAST per questo gruppo: valore applicato ECOFF ({ui.n(bpg['ecoff'], 3)} "
                         f"mg/L). {bpg.get('nota', '')}".rstrip())
    righe += ["", "Commento:", "", commento.strip(), ""]
    if ricontrollo:
        righe.append(f"Ricontrolla dosaggio {ricontrollo}.")
    if bibliografia:
        righe += ["", "Bibliografia:"] + [f"{i}. {b}" for i, b in enumerate(bibliografia, 1)]
    return "\n".join(righe)

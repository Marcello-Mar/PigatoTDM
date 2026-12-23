"""
Regole di interpretazione per il modulo referti (32 farmaci di tdm_data.json).

Le soglie numeriche vengono da tdm_data.json (Gatti et al. Crit Care
2022;26:178; Gatti & Pea, Expert Rev Clin Pharmacol 2023;16:1035, programma
ECPA, più le sintesi per agente citate in 'src'). Qui sono solo tradotte in
fasce eseguibili. La proposta è sempre un suggerimento: l'operatore la
conferma o la modifica prima di generare il referto.

Tipi di regola
  css   rapporto Css (o Cmin) / MIC con le fasce ECPA dei beta-lattamici
  range concentrazione assoluta (Cmin o Css) in fasce con azione
  auc   AUC24 da Css continua o da due livelli; target AUC/MIC
  amino picco/MIC e valle (monosomministrazione)
  fq    fluorochinoloni: Cmax/MIC, AUC/MIC, valle
  fauc  fosfomicina: fAUC24/MIC per patogeno
  smx   cotrimossazolo: picchi di TMP e SMX
  info  nessuna regola di concentrazione validata
"""

import math

# Fasce ECPA dei beta-lattamici (tdm_data.json, 'dec'/'inc')
FASCE_CSS = [
    (0, 2, 'AUMENTA', +50),
    (2, 4, 'AUMENTA', +25),
    (4, 8, 'MANTIENI', 0),
    (8, 10, 'RIDUCI', -25),
    (10, math.inf, 'RIDUCI', -50),
]

REGOLE = {
    # ---------------- beta-lattamici tradizionali ----------------
    'piperacillin-tazobactam': {'tipo': 'css', 'analita': 'piperacillina', 'tox': 361, 'tox_css': 157.2,
                                'tox_txt': 'neurotossicità', 'tox_fonte': ('tox_pip', 'tox_bl'),
                                'comp': {'nome': 'tazobactam', 'CT': 4.0}},
    'meropenem': {'tipo': 'css', 'analita': 'meropenem', 'tox': 64.2, 'tox_css': 64.2,
                  'tox_txt': 'neurotossicità', 'tox_fonte': ('tox_bl',),
                  'tox_nota': 'Soglia ricavata su Cmin (Imani 2017), applicata anche alla Css in infusione '
                              'continua; nefrotossicità più probabile oltre 44,45 mg/L.',
                  'nota': 'VAP: restringere a Css/MIC 6–8.'},
    'ceftazidime': {'tipo': 'css', 'analita': 'ceftazidima', 'tox': 78, 'tox_css': 78, 'tox_debole': True,
                    'tox_txt': 'neurotossicità', 'tox_fonte': ('tox_caz',),
                    'tox_nota': 'Soglia proposta da un\'analisi ROC su casi pubblicati (Vanneste 2024), '
                                'non validata in modo prospettico.'},
    'cefepime': {'tipo': 'css', 'analita': 'cefepime', 'tox': 36, 'tox_css': 63,
                 'tox_txt': 'neurotossicità', 'tox_fonte': ('tox_fep_lau', 'tox_fep_hardi'),
                 'tox_nota': 'Cmin 36 mg/L in somministrazione intermittente (Lau 2020; eventi già sopra '
                             '20 mg/L), Css 63 mg/L in infusione continua (Hardi 2025).'},
    'ampicillin': {'tipo': 'css', 'analita': 'ampicillina', 'tox': None, 'tox_nd': True},
    'ampicillin-sulbactam': {'tipo': 'css', 'analita': 'ampicillina', 'tox': None, 'tox_nd': True},
    # ---------------- nuovi beta-lattamici ----------------
    'avibactam-ceftazidime': {'tipo': 'css', 'analita': 'ceftazidima', 'tox': 78, 'tox_css': 78, 'tox_debole': True,
                              'tox_txt': 'neurotossicità', 'tox_fonte': ('tox_caz',),
                              'tox_nota': 'Soglia della ceftazidima (Vanneste 2024) applicata alla quota di '
                                          'ceftazidima dell\'associazione; per avibactam nessuna soglia pubblicata.',
                              'comp': {'nome': 'avibactam', 'CT': 4.0}},
    'meropenem-vaborbactam': {'tipo': 'css', 'analita': 'meropenem', 'tox': 64.2, 'tox_css': 64.2, 'tox_debole': True,
                              'tox_txt': 'neurotossicità', 'tox_fonte': ('tox_bl',),
                              'tox_nota': 'Soglia del meropenem (Imani 2017); per vaborbactam nessuna soglia '
                                          'pubblicata.',
                              'nota': 'Vaborbactam: target AUC/MIC > 24 (non valutato in automatico).'},
    'cefiderocol': {'tipo': 'css', 'analita': 'cefiderocol', 'tox': None, 'tox_nd': True},
    'ceftobiprole': {'tipo': 'css', 'analita': 'ceftobiprolo', 'tox': None, 'tox_nd': True},
    'ceftaroline': {'tipo': 'css', 'analita': 'ceftarolina', 'tox': None,
                    'tox_nd': True,
                    'nota': 'Indice fT>MIC: fasce ECPA applicate a Cmin/Css per analogia; '
                            'nessuna soglia di tossicità validata.'},
    'ceftolozane-tazobactam': {'tipo': 'css', 'analita': 'ceftolozano', 'tox': None, 'tox_nd': True,
                               'comp': {'nome': 'tazobactam', 'CT': 4.0}},
    'avibactam-aztreonam': {'tipo': 'info', 'analita': 'aztreonam', 'tox_nd': True,
                            'nota': 'Nessuna regola di concentrazione validata: aztreonam 60% fT>MIC '
                                    '(MIC nominale 8) + avibactam 50% fT>CT 2,5 mg/L; dosaggio guidato '
                                    'dalla funzione renale.'},
    # ---------------- concentrazione assoluta ----------------
    'linezolid': {'tipo': 'range', 'analita': 'linezolid', 'livello': 'Cmin', 'target': (2, 8),
                  'fasce': [(0, 1, 'AUMENTA', +50), (1, 2, 'AUMENTA', +25), (2, 8, 'MANTIENI', 0),
                            (8, 15, 'RIDUCI', -25), (15, math.inf, 'RIDUCI', -50)],
                  'tox': 8, 'tox_txt': 'trombocitopenia'},
    'fluconazole': {'tipo': 'range', 'analita': 'fluconazolo', 'livello': 'Cmin', 'target': (10, 20),
                    'fasce': [(0, 10, 'AUMENTA', +25), (10, 30, 'MANTIENI', 0),
                              (30, 50, 'RIDUCI', -25), (50, math.inf, 'RIDUCI', -50)],
                    'tox_nd': True},
    'voriconazole': {'tipo': 'range', 'analita': 'voriconazolo', 'livello': 'Cmin', 'target': (1, 3),
                     'fasce': [(0, 1, 'ACCORCIA INTERVALLO', 0), (1, 3.5, 'MANTIENI', 0),
                               (3.5, 8, 'RIDUCI', -25), (8, math.inf, 'SOSPENDI', -100)],
                     'tau_accorcia': 8, 'tox': 3.5, 'tox_txt': 'epatotossicità e neurotossicità',
                     'nota': 'Gatti 2022, tab. 1: Cmin < 1 → ogni 6–8 h; Cmin 3,5–8 → −25/−50%; > 8–10 → stop.'},
    'posaconazole': {'tipo': 'range', 'analita': 'posaconazolo', 'livello': 'Cmin', 'target': (1, 3),
                     'fasce': [(0, 1, 'ACCORCIA INTERVALLO', 0), (1, 3, 'MANTIENI', 0), (3, math.inf, 'RIDUCI', -25)],
                     'tau_accorcia': 12, 'tox': 3, 'tox_txt': 'pseudoiperaldosteronismo',
                     'nota': 'Gatti 2022, tab. 1: Cmin < 1 → ogni 12 h; Cmin > 3 → −25/−50%.'},
    'isavuconazole': {'tipo': 'range', 'analita': 'isavuconazolo', 'livello': 'Cmin', 'target': (1, 5),
                      'fasce': [(0, 1, 'AUMENTA', +25), (1, 5, 'MANTIENI', 0), (5, math.inf, 'RIDUCI', -25)],
                      'tox': 5, 'tox_txt': 'disturbi gastrointestinali',
                      'nota': 'Gatti 2022, tab. 1: target 1–7, tossicità > 5,1 (si usa 5, come la soglia di riduzione); −25/−50% se > 5, +25/+50% se < 1.'},
    'ganciclovir-ganciclovir': {'tipo': 'range', 'analita': 'ganciclovir', 'livello': 'Cmin', 'target': (0.7, 2),
                                'tox_nd': True,
                                'fasce': [(0, 0.5, 'ACCORCIA INTERVALLO', 0), (0.5, 2, 'MANTIENI', 0),
                                          (2, 5, 'RIDUCI', -25), (5, math.inf, 'SOSPENDI', -100)],
                                'tau_accorcia': 8,
                                'nota': 'Gatti 2022, tab. 1: Cmin < 0,5 → ogni 6–8 h; tra 0,5 e 0,7 '
                                        'sotto target, rivalutare; Cmin 2–5 → −25/−50%; > 5 → stop.'},
    'aciclovir': {'tipo': 'range', 'analita': 'aciclovir', 'livello': 'Cmin', 'target': (1, 3),
                  'tox_nd': True,
                  'fasce': [(0, 0.5, 'ACCORCIA INTERVALLO', 0), (0.5, 3, 'MANTIENI', 0),
                            (3, 5, 'RIDUCI', -25), (5, math.inf, 'SOSPENDI', -100)],
                  'tau_accorcia': 6,
                  'nota': 'Gatti 2022, tab. 1: Cmin < 0,5 → ogni 6 h; tra 0,5 e 1 sotto target, '
                          'rivalutare; Cmin 3–5 → −25/−50%; > 5 → stop.'},
    'teicoplanin': {'tipo': 'range', 'analita': 'teicoplanina', 'livello': 'Cmin', 'target': (15, 30),
                    'fasce': [(0, 10, 'AUMENTA', +25), (10, 15, 'AUMENTA', +25), (15, 30, 'MANTIENI', 0),
                              (30, math.inf, 'SOSPENDI', -100)],
                    'tox': 40, 'tox_txt': 'nefrotossicità',
                    'nota': 'Target 15–30 mg/L (MRSA grave), 20–40 mg/L (infezioni complicate); '
                            'Cmin > 30: sospendere, ridosare (a dose più bassa) quando 10–30 mg/L; target 20–40 '
                            'nelle infezioni complicate: in quel caso valutare se mantenere. Nell\'insufficienza '
                            'renale preferire l\'allungamento dell\'intervallo.'},
    'colistin': {'tipo': 'range', 'analita': 'colistina', 'livello': 'Css', 'target': (2, 2.5),
                 'fasce': [(0, 2, 'AUMENTA', +25), (2, 2.5, 'MANTIENI', 0), (2.5, math.inf, 'RIDUCI', -25)],
                 'tox': 2.5, 'tox_txt': 'nefrotossicità',
                 'nota': 'Css,avg ≈ valle al giorno 3–4. Target pratico ~2 mg/L (AUCss,24 ~50 mg·h/L).'},
    'dalbavancin': {'tipo': 'range', 'analita': 'dalbavancina', 'livello': 'Cmin', 'target': (8.04, None),
                    'tox_nd': True,
                    'fasce': [(0, 8.04, 'AUMENTA', 0), (8.04, math.inf, 'MANTIENI', 0)],
                    'nota': 'Farmaco a lunga emivita: per la data della prossima dose usare il modulo '
                            'bayesiano (forecast). Sotto target: dose aggiuntiva da 1500 mg (adulto).'},
    # ---------------- AUC ----------------
    'vancomycin': {'tipo': 'auc', 'analita': 'vancomicina', 'auc_mic': (400, 600), 'tox_auc': 600,
                   'tox_valle': 20, 'tox_txt': 'danno renale acuto', 'tox_fonte': ('vanco', 'tox_vanco_ci'),
                   'tox_nota': 'AUC24 > 600 mg·h/L (Rybak 2020) e valle ≥ 20 mg/L; in infusione continua '
                               'corrisponde a una Css oltre 25 mg/L (nefrotossicità osservata con Css media '
                               '28 mg/L, Chambers 2020).'},
    'daptomycin': {'tipo': 'auc', 'analita': 'daptomicina', 'auc_mic': (666, 939), 'tox_valle': 24.3,
                   'tox_auc': 939, 'tox_txt': 'rialzo del CPK e miopatia', 'tox_fonte': ('dapto_cpk',),
                   'nota': 'AUC24/MIC ≥ 666 (S. aureus); E. faecium fAUC/MIC 27–143. '
                           'Per la stima bayesiana usare il modulo dedicato.'},
    # ---------------- aminoglicosidi ----------------
    'gentamicin': {'tipo': 'amino', 'analita': 'gentamicina', 'picco_mic': 8, 'valle_max': 1.0,
                   'valle_tox': 2.0, 'tox_txt': 'nefro/ototossicità'},
    'amikacin': {'tipo': 'amino', 'analita': 'amikacina', 'picco_mic': 8, 'valle_max': 2.5,
                 'valle_tox': 5.0, 'tox_txt': 'nefro/ototossicità'},
    'tobramycin': {'tipo': 'amino', 'analita': 'tobramicina', 'picco_mic': 10, 'valle_max': 1.0,
                   'valle_tox': 2.0, 'tox_txt': 'nefrotossicità'},
    # ---------------- fluorochinoloni ----------------
    'levofloxacin': {'tipo': 'fq', 'analita': 'levofloxacina', 'cmax_mic': 10, 'auc_mic': 125, 'valle_max': 2,
                     'tox_nd': True,
                     'nota': 'Valle > 2 mg/L: distanziare a ogni 36–48 h (tenere comunque < 3 mg/L).'},
    'ciprofloxacin': {'tipo': 'fq', 'analita': 'ciprofloxacina', 'cmax_mic': 10, 'auc_mic': 125, 'valle_max': 2,
                      'tox_nd': True},
    # ---------------- altri ----------------
    'fosfomycin': {'tipo': 'fauc', 'analita': 'fosfomicina', 'fu': 1.0, 'tox_nd': True,
                   'target_per_gruppo': {'s_aureus': (20, 75), 'enterobacterales': (83.3, None),
                                         'p_aeruginosa': (40.8, None)}},
    'sulfamethoxazole-trimethoprim': {'tipo': 'smx', 'analita': 'cotrimossazolo',
                                      'tmp': (5, 15), 'smx': (100, 200)},
}


# ------------------------------------------------------------------
# Stabilità in soluzione a temperatura ambiente e infusione continua (PubMed ed eMC, 23/12/2026: per
# diversi studi è stato letto solo l'abstract; criterio degli studi: ≥ 90% della concentrazione iniziale).
#
# INSTABILI: nessuna fonte arriva a un turno di 12 h, l'infusione continua non è selezionabile.
# La chiave è cercata dentro l'id del farmaco, così il blocco vale anche per associazioni aggiunte
# in seguito a tdm_targets.json (oggi nessuna di queste molecole è tra i 32 farmaci). Conta la prima
# chiave trovata: relebactam sta prima di imipenem. 'max_h' limita anche la durata dell'infusione
# estesa, che altrimenti permetterebbe di inserire 24 h.
INSTABILI = {
    'clavulan': {'max_h': 4.0, 'testo':
                 "acido clavulanico ≥ 90% per 4,0 h a 25 °C (Kamalpersad 2024, doi:10.2147/DDDT.S474850); "
                 "amoxicillina in associazione 5,9–8,8 h a 23–25 °C (Fawaz 2020, doi:10.2147/DDDT.S230459); "
                 "RCP: infusione entro 60 min dalla preparazione"},
    'relebactam': {'max_h': 2.0, 'testo':
                   "RCP Recarbrio: non più di 2 h tra inizio della ricostituzione e fine dell'infusione; "
                   "imipenem −10% in 3,5 h a 25 °C (Viaene 2002, doi:10.1128/AAC.46.8.2327-2332.2002)"},
    'imipenem': {'max_h': 3.0, 'testo':
                 "imipenem −10% in 3,5 h a 25 °C (Viaene 2002, doi:10.1128/AAC.46.8.2327-2332.2002); "
                 "a 10 mg/mL stabile 3–6 h secondo la marca (Sornsuvit 2021, doi:10.1177/15593258211059325)"},
}

# STABILITA_LIMITATA: le fonti divergono o la stabilità dipende da concentrazione, solvente o luce.
# L'infusione continua resta possibile, con un avviso a schermo: la scelta è dell'operatore.
STABILITA_LIMITATA = {
    'meropenem': "a 12 mg/mL in NaCl 0,9% stabile 30 h a 25 °C (Fernández-Rubio 2023, "
                 "doi:10.3390/pharmaceutics15122705); a 20 mg/mL 17,5 h a 22 °C, con cambio della soluzione "
                 "consigliato ogni 12 h (doi:10.3390/antibiotics10060715); a 41,7 mg/mL 8 h in NaCl 0,9% e "
                 "4 h in glucosio 5% (Loeuille 2022, doi:10.3390/antibiotics11040458). Viaene 2002 sconsiglia "
                 "l'infusione continua: −10% in 5,15 h a 25 °C (doi:10.1128/AAC.46.8.2327-2332.2002).",
    'meropenem-vaborbactam': "RCP: 4 h a 25 °C dopo diluizione; 4–16 mg/mL stabile 12 h a 24 °C, durata massima "
                             "dello studio (Chen 2020, doi:10.1016/j.clinthera.2020.01.021); 12 mg/mL stabile 30 h a "
                             "25 °C (Fernández-Rubio 2023, doi:10.3390/pharmaceutics15122705).",
    'ampicillin': "in NaCl 0,9% stabile 24–30 h a 25 °C fino a 24 mg/mL (Huskey 2021, "
                  "doi:10.1177/0018578720925389; Herrera-Hidalgo 2020, doi:10.1128/AAC.00309-20); a 50 mg/mL, dopo "
                  "refrigerazione, non utilizzabile a temperatura ambiente (Rodríguez-Martínez 2023, "
                  "doi:10.3390/pharmaceutics15082099); instabile a 24 h in tutte le soluzioni provate da "
                  "Nakamura 2018 (doi:10.1016/j.jiac.2018.04.003).",
    'ampicillin-sulbactam': "il limite è quello dell'ampicillina, il sulbactam è più stabile (Mushinsky 1986, "
                            "doi:10.1093/clinids/8.supplement_5.s523). Ampicillina da sola in NaCl 0,9%: 24–30 h a "
                            "25 °C fino a 24 mg/mL (doi:10.1177/0018578720925389; doi:10.1128/AAC.00309-20), non "
                            "utilizzabile a 50 mg/mL (doi:10.3390/pharmaceutics15082099).",
    'ceftaroline': "RCP: 6 h a 25 °C dopo diluizione; a 6 mg/mL stabile 24 h a 25 °C e 12 h a 30 °C "
                   "(Al Madfai 2018, doi:10.1136/ejhpharm-2017-001221).",
    'ceftobiprole': "RCP, a 25 °C: 2 mg/mL in NaCl 0,9% 24 h al riparo dalla luce, 8 h alla luce; 4 mg/mL (sotto i "
                    "12 anni) 8 h in NaCl 0,9%, 24 h in glucosio 5% al riparo dalla luce. A 6,25 mg/mL in NaCl 0,9% "
                    "stabile 24 h a 25 °C (Esteban-Cartelle 2025, doi:10.1007/s40121-025-01174-7).",
    'cefiderocol': "RCP: 6 h a 25 °C dopo diluizione; a 62,5 mg/mL 12 h (Loeuille 2023, "
                   "doi:10.1136/ejhpharm-2021-002935) o 24 h (Loeuille 2022, doi:10.3390/antibiotics11040458); a "
                   "12 mg/mL 72 h a 25 °C (Fernández-Rubio 2023, doi:10.3390/pharmaceutics15122705).",
    'sulfamethoxazole-trimethoprim': "il trimetoprim dipende dalla diluizione: 1:25 stabile 48 h, 1:20 14–24 h, 1:15 "
                                     "2–4 h, 1:10 1 h; controllare la precipitazione (PMID 2785757). Le fasce del "
                                     "referto valgono per i picchi, non per una Css.",
}


def instabile(fid):
    """Voce di INSTABILI per il farmaco (infusione continua non selezionabile), oppure None."""
    return next((v for k, v in INSTABILI.items() if k in (fid or '')), None)



def classifica_fasce(valore, fasce):
    for lo, hi, azione, pct in fasce:
        if lo <= valore < hi:
            return azione, pct
    return fasce[-1][2], fasce[-1][3]


def arrotonda_dose(mg):
    """Arrotonda una dose giornaliera a un passo clinicamente leggibile."""
    if mg is None or mg <= 0:
        return mg
    if mg >= 4000:
        passo = 500
    elif mg >= 1000:
        passo = 250
    elif mg >= 200:
        passo = 25
    elif mg >= 50:
        passo = 5
    else:
        passo = 1 if mg >= 10 else 0.1
    return round(mg / passo) * passo


def auc_da_due_livelli(c1, t1, c2, t2, tau, tinf):
    """
    AUC su un intervallo (Sawchuk-Zaske, 1 cmt): C1 e C2 prelevati in fase di
    eliminazione ai tempi t1 < t2 (h dall'inizio dell'infusione).
    Restituisce (AUC24, Cmax a fine infusione, Cmin a fine intervallo, ke).
    """
    if not (c1 > 0 and c2 > 0 and t2 > t1 and tau > 0):
        return None
    ke = math.log(c1 / c2) / (t2 - t1)
    if ke <= 0:
        return None
    cmax = c1 * math.exp(ke * (t1 - tinf))
    cmin = c2 * math.exp(-ke * (tau - t2))
    auc_tau = (cmax + cmin) / 2 * tinf + (cmax - cmin) / ke
    return auc_tau * 24.0 / tau, cmax, cmin, ke


def descrivi_rene(egfr):
    if egfr is None:
        return None
    if egfr < 30:
        return "funzionalità renale gravemente ridotta"
    if egfr < 60:
        return "funzionalità renale ridotta"
    if egfr <= 130:
        return "funzionalità renale nella norma"
    return "clearance renale aumentata (ARC)"


# ------------------------------------------------------------------
# Bibliografia del referto (verificata su PubMed, 24/11/2026)
BIB = {
    'ecpa_cc': ("Gatti M, Cojutti PG, Bartoletti M, et al. Expert clinical pharmacological advice may make an "
                "antimicrobial TDM program for emerging candidates more clinically useful in tailoring therapy of "
                "critically ill patients. Crit Care. 2022;26:178. doi:10.1186/s13054-022-04050-9"),
    'ecpa_rev': ("Gatti M, Pea F. The expert clinical pharmacological advice program for tailoring on real-time "
                 "antimicrobial therapies with emerging TDM candidates in special populations: how the ugly duckling "
                 "turned into a swan. Expert Rev Clin Pharmacol. 2023;16(11):1035-1051. "
                 "doi:10.1080/17512433.2023.2274984"),
    'vanco': ("Rybak MJ, Le J, Lodise TP, et al. Therapeutic monitoring of vancomycin for serious methicillin-resistant "
              "Staphylococcus aureus infections: a revised consensus guideline and review by ASHP, IDSA, PIDS and SIDP. "
              "Am J Health Syst Pharm. 2020;77(11):835-864. doi:10.1093/ajhp/zxaa036"),
    'dapto_cpk': ("Bhavnani SM, Rubino CM, Ambrose PG, Drusano GL. Daptomycin exposure and the probability of "
                  "elevations in the creatine phosphokinase level: data from a randomized trial of patients with "
                  "bacteremia and endocarditis. Clin Infect Dis. 2010;50(12):1568-74. doi:10.1086/652767"),
    'tox_bl': ("Imani S, Buscher H, Marriott D, Gentili S, Sandaradura I. Too much of a good thing: a retrospective study "
               "of β-lactam concentration-toxicity relationships. J Antimicrob Chemother. 2017;72(10):2891-2897. "
               "doi:10.1093/jac/dkx209"),
    'tox_pip': ("Quinton MC, Bodeau S, Kontar L, et al. Neurotoxic concentration of piperacillin during continuous "
                "infusion in critically ill patients. Antimicrob Agents Chemother. 2017;61(9):e00654-17. "
                "doi:10.1128/AAC.00654-17"),
    'tox_caz': ("Vanneste D, et al. Ceftazidime-related neurotoxicity in a patient with renal impairment: a case "
                "report and literature review. Infection. 2024;52(3):1113-1123. doi:10.1007/s15010-023-02167-9"),
    'tox_fep_lau': ("Lau C, et al. A retrospective study to determine the cefepime-induced neurotoxicity threshold "
                    "in hospitalized patients. J Antimicrob Chemother. 2020;75(3):718-725. doi:10.1093/jac/dkz476"),
    'tox_fep_hardi': ("Hardi H, et al. Unveiling predisposing factors for cefepime-induced neurotoxicity: a "
                      "systematic review and meta-analysis. Br J Clin Pharmacol. 2025;91(8):2192-2204. "
                      "doi:10.1002/bcp.70120"),
    'tox_vanco_ci': ("Chambers ST, et al. Determinants of vancomycin nephrotoxicity when administered to outpatients "
                     "as a continuous 24-hour infusion. Int J Antimicrob Agents. 2020;55(6):105972. "
                     "doi:10.1016/j.ijantimicag.2020.105972"),
    'eucast': ("EUCAST. Breakpoint tables for interpretation of MICs and zone diameters, version 16.1 "
               "(valida dal 24/06/2026). https://www.eucast.org"),
}


def bibliografia(fid, tipo, ag, empirica=False):
    """Voci di bibliografia pertinenti al farmaco e al tipo di regola."""
    voci = []
    if tipo == 'css' or 'ECPA' in (ag.get('tim') or ''):
        voci += [BIB['ecpa_cc'], BIB['ecpa_rev']]
    for k in (REGOLE.get(fid) or {}).get('tox_fonte', ()):
        if BIB[k] not in voci:
            voci.append(BIB[k])
    if fid == 'vancomycin':
        voci.append(BIB['vanco'])
    if empirica:
        voci.append(BIB['eucast'])
    return voci


def soglia_tox(regola, continua):
    """
    Riga fissa 'Soglia di tossicità' del referto: la soglia applicata, oppure
    l'indicazione che in letteratura non ce n'è una validata.
    Restituisce (testo, nota); nota è None se non serve.
    """
    def n(x):
        return f"{x:g}".replace('.', ',')
    an, tipo = regola['analita'], regola['tipo']
    txt = regola.get('tox_txt', '')
    suf = f" ({txt})" if txt else ""
    if tipo == 'css' and regola.get('tox'):
        thr = regola.get('tox_css') if (continua and regola.get('tox_css')) else regola['tox']
        debole = "; evidenza limitata, soglia da confermare" if regola.get('tox_debole') else ""
        return f"{an} {'Css' if continua else 'Cmin'} > {n(thr)} mg/L{suf}{debole}", regola.get('tox_nota')
    if tipo == 'range' and regola.get('tox'):
        return f"{an} {regola.get('livello', 'Cmin')} > {n(regola['tox'])} mg/L{suf}", None
    if tipo == 'auc':
        parti = []
        if regola.get('tox_auc'):
            parti.append(f"AUC24 > {n(regola['tox_auc'])} mg·h/L")
        if regola.get('tox_valle'):
            parti.append(f"{'Cmin' if regola['analita'] == 'daptomicina' else 'valle'} "
                         f"≥ {n(regola['tox_valle'])} mg/L")
        return f"{an}: " + " o ".join(parti) + suf, regola.get('tox_nota')
    if tipo == 'amino':
        return (f"{an} valle > {n(regola['valle_tox'])} mg/L{suf}; obiettivo di valle < {n(regola['valle_max'])} mg/L"), None
    if tipo == 'fq':
        return (f"nessuna soglia di tossicità definita per {an}: si mantiene la valle < {n(regola['valle_max'])} mg/L "
                "per limitare tossicità e resistenze"), regola.get('nota')
    if tipo == 'smx':
        return (f"trimetoprim > {n(regola['tmp'][1])} mg/L; sulfametossazolo > {n(regola['smx'][1])} mg/L "
                "(delirium, iperkaliemia, acidosi, mioclono)"), None
    return (f"nessuna soglia di tossicità validata in letteratura per {an}: sorveglianza clinica"), None

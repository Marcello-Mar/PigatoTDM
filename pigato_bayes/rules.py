"""
Regole di interpretazione per il modulo referti (35 farmaci di tdm_targets.json).

Le soglie numeriche vengono da tdm_targets.json (Gatti et al. Crit Care
2022;26:178; Gatti & Pea, Expert Rev Clin Pharmacol 2023;16:1035, programma
ECPA, più le sintesi per agente citate in 'src'). Qui sono solo tradotte in
fasce eseguibili. Le percentuali di aumento e riduzione vengono dalla tabella 1
di Gatti 2022: Gatti & Pea 2023 pubblica solo target e soglie di tossicità, e
non va citata per gli aggiustamenti di dose. La proposta è sempre un suggerimento: l'operatore la
conferma o la modifica prima di generare il referto.

Tipi di regola
  css   rapporto Css (o Cmin) / MIC con le fasce ECPA dei beta-lattamici; se la
        regola ha 'fu' il rapporto è sulla frazione libera (Gatti 2025)
  range concentrazione assoluta (Cmin o Css) in fasce con azione
  auc   AUC24 da Css continua o da due livelli. 'auc' è l'intervallo di AUC24
        assoluta (mg·h/L, riferito a MIC 1); 'auc_mic_min' il rapporto minimo
        AUC24/MIC, se la fonte lo applica alla MIC misurata
  amino picco/MIC e valle (monosomministrazione)
  fq    fluorochinoloni: Cmax/MIC, AUC/MIC, valle
  fauc  fosfomicina: fAUC24/MIC per patogeno
  smx   cotrimossazolo: picchi di TMP e SMX
  info  nessuna regola di concentrazione validata
"""

import math

from .models import DALBA_SOGLIA_DEFAULT

# Fasce ECPA dei beta-lattamici (tdm_targets.json, 'dec'/'inc')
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
                                'non validata in modo prospettico. La tabella 1 di Gatti & Pea 2023 accorpa '
                                'ceftazidima e cefepime, ma nel testo i 36 mg/L valgono solo per il cefepime.'},
    'cefepime': {'tipo': 'css', 'analita': 'cefepime', 'tox': 36, 'tox_css': 63,
                 'tox_txt': 'neurotossicità', 'tox_fonte': ('tox_fep_lau', 'tox_fep_hardi'),
                 'tox_nota': "Cmin 36 mg/L in somministrazione intermittente (Lau 2020; i singoli studi danno "
                             "soglie fra 16 e 49,5 mg/L, le linee guida francesi 20). In infusione continua "
                             "63 mg/L, dalle regressioni di due studi riuniti da Hardi 2025: concentrazione "
                             "associata alla neurotossicità (sensibilità e specificità 60–82%), non un limite "
                             "di sicurezza; le linee guida francesi indicano 35 mg/L, su quattro soli casi.",
                 'assunto': "soglia in infusione continua non univoca: Hardi 2025 non la ricava dalla propria "
                            "meta-analisi e la letteratura riporta 35, 36 e 63 mg/L. Applicato 63 (scelta del "
                            "servizio), unico valore ricavato da dati di infusione continua."},
    'ampicillin': {'tipo': 'css', 'analita': 'ampicillina', 'tox': None, 'tox_nd': True},
    'ampicillin-sulbactam': {'tipo': 'css', 'analita': 'ampicillina', 'tox': None, 'tox_nd': True},
    'cefazolin': {'fonte_target': ('bl_fr', 'cefa_ped'), 'tipo': 'css', 'analita': 'cefazolina', 'fu_sat': 'cefazolina',
                  'ecoff': 2.0, 'tox': 100, 'tox_css': 100, 'tox_debole': True,
                  'tox_txt': 'neurotossicità', 'tox_fonte': ('cefa_zeller', 'cefa_rivaud', 'cefa_binding'),
                  'tox_nota': 'Nessuna soglia di tossicità della cefazolina è stata ricavata da dati di '
                              'concentrazione: il limite di 100 mg/L sulla concentrazione totale è quello '
                              'assunto da Salvador 2021 e Rivaud 2025 nel bambino critico, e nasce '
                              'dall\'osservazione di Zeller 2009 (nessuna tossicità sotto i 100 mg/L in '
                              'infusione continua; un evento avverso a 127 mg/L).',
                  'assunto': 'due punti. 1) Le fasce ECPA dei beta-lattamici sono applicate per analogia: la '
                             'fonte della cefazolina (Guilhaumou 2019) dà un target di frazione libera ≥ 4 × MIC '
                             'e un limite superiore, non fasce di aggiustamento. 2) Il limite di 100 mg/L è '
                             'assunto, non ricavato da una relazione concentrazione-tossicità.'},
    'ceftriaxone': {'fonte_target': ('bl_fr', 'cef_ped'), 'tipo': 'css', 'analita': 'ceftriaxone', 'fu_sat': 'ceftriaxone',
                    'ecoff': 0.5, 'tox': 100, 'tox_css': 100, 'tox_debole': True,
                    'tox_txt': 'eventi avversi, soprattutto neurologici',
                    'tox_fonte': ('cef_leturnier', 'cef_binding'),
                    'tox_nota': 'Valle totale > 100 mg/L: in 196 adulti trattati ad alte dosi per infezione '
                                'del SNC si associava agli eventi avversi da ceftriaxone (OR 4,06, IC 95% '
                                '1,31–12,60), con sensibilità 40% e specificità 85% (Le Turnier 2019). È una '
                                'soglia scelta per l\'alta specificità, su un esito composito e non sulla sola '
                                'neurotossicità; non è validata nel bambino.',
                    'assunto': 'le fasce ECPA dei beta-lattamici sono applicate per analogia: la fonte del '
                               'ceftriaxone (Guilhaumou 2019) dà un target di frazione libera ≥ 4 × MIC e un '
                               'limite superiore, non fasce di aggiustamento.'},
    'oxacillin': {'fonte_target': ('bl_fr', 'oxa_neo'), 'tipo': 'css', 'analita': 'oxacillina', 'fu': 0.10, 'ecoff': 0.5,
                  'tox_sorveglianza': 'e controllo delle transaminasi, perché l\'epatotossicità '
                                      'dell\'oxacillina non dipende dalla concentrazione',
                  'tox': None, 'tox_nd': True, 'tox_fonte': ('oxa_neuville', 'oxa_maraqa'),
                  'tox_nota': 'Nessuna soglia validata. In 62 adulti critici trattati con oxacillina o '
                              'cloxacillina gli undici con eventi neurologici avevano valli totali fra 97 e '
                              '302 mg/L, misurate però con metodo microbiologico, che comprende i metaboliti '
                              'attivi (Neuville 2017). Indipendente dalla concentrazione, l\'epatotossicità: '
                              'nel 22% dei bambini in terapia parenterale domiciliare (Maraqa 2002). '
                              'Controllare le transaminasi.',
                  'assunto': 'due punti. 1) Frazione libera fissa al 10%: nessun modello di legame proteico è '
                             'pubblicato per l\'oxacillina; il 10% è il valore di letteratura usato da Lee 2026 '
                             'nel neonato e da Neuville 2017 nell\'adulto, e sottostima la quota libera quando '
                             'l\'albumina è bassa. 2) Il target 20–50 mg/L totali di Guilhaumou 2019 è della '
                             'cloxacillina, applicato all\'oxacillina per analogia; le fasce ECPA sono a loro '
                             'volta applicate per analogia.'},
    # ---------------- nuovi beta-lattamici ----------------
    'avibactam-ceftazidime': {'tipo': 'css', 'analita': 'ceftazidima', 'tox': 78, 'tox_css': 78, 'tox_debole': True,
                              'tox_txt': 'neurotossicità', 'tox_fonte': ('tox_caz',),
                              'tox_nota': 'Soglia della ceftazidima (Vanneste 2024) applicata alla quota di '
                                          'ceftazidima dell\'associazione; Gatti 2025 usa 104 mg/L. Per avibactam '
                                          'nessuna soglia pubblicata.',
                              'fu': 0.90, 'comp': {'nome': 'avibactam', 'CT': 4.0, 'fu': 0.93, 'congiunto': True}},
    'meropenem-vaborbactam': {'tipo': 'css', 'analita': 'meropenem', 'fu': 0.98, 'tox': 64.2, 'tox_css': 64.2, 'tox_debole': True,
                              'tox_txt': 'neurotossicità', 'tox_fonte': ('tox_bl',),
                              'tox_nota': 'Soglia del meropenem (Imani 2017); per vaborbactam nessuna soglia '
                                          'pubblicata.',
                              'nota': 'Vaborbactam: target fAUC24/CT 24–96 con CT 8 mg/L, non valutato in automatico; '
                                      'in infusione continua equivale a una Css totale di almeno 12 mg/L '
                                      '(frazione libera 0,67).'},
    'cefiderocol': {'tipo': 'css', 'analita': 'cefiderocol', 'fu': 0.42, 'tox': None, 'tox_nd': True},
    'ceftobiprole': {'tipo': 'css', 'analita': 'ceftobiprolo', 'fu': 0.84, 'tox': None, 'tox_nd': True},
    'ceftaroline': {'tipo': 'css', 'analita': 'ceftarolina', 'tox': None,
                    'tox_nd': True,
                    'assunto': 'le fasce ECPA dei beta-lattamici sono applicate per analogia: la fonte della '
                               'ceftarolina usa %fT>MIC e non pubblica fasce di aggiustamento sulla Css.',
                    'nota': 'Indice fT>MIC: fasce ECPA applicate a Cmin/Css per analogia; '
                            'nessuna soglia di tossicità validata.'},
    # target congiunto con il tazobactam solo negli Enterobacterales ESBL (Gatti 2025, tab. 1, nota)
    'ceftolozane-tazobactam': {'tipo': 'css', 'analita': 'ceftolozano', 'fu': 0.80, 'tox': None, 'tox_nd': True,
                               'comp': {'nome': 'tazobactam', 'CT': 4.0, 'fu': 0.77,
                                        'congiunto': ('enterobacterales',)}},
    'avibactam-aztreonam': {'fonte_target': ('atm_avi',), 'tipo': 'info', 'analita': 'aztreonam', 'tox_nd': True,
                            'nota': 'Nessuna regola di concentrazione validata: aztreonam 60% fT>MIC '
                                    '(MIC nominale 8) + avibactam 50% fT>CT 2,5 mg/L è il target congiunto con cui '
                                    'sono state scelte le dosi (Das 2024); dosaggio guidato dalla funzione '
                                    'renale.'},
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
                      'assunto': 'soglia di tossicità 5 mg/L: la fonte dà 5,1 mg/L come soglia e > 5 come limite '
                                 'di riduzione, qui si usa 5 per entrambe (scelta del servizio).',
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
                    'tox': 40, 'tox_txt': 'trombocitopenia; nefrotossicità da 60 mg/L', 'tox_fonte': ('teico',),
                    'nota': 'Target 15–30 mg/L (MRSA non complicato), 20–40 mg/L (endocardite, osteomielite e altre '
                            'infezioni gravi o complicate; Hanai 2022); '
                            'Cmin > 30: sospendere, ridosare (a dose più bassa) quando 10–30 mg/L; target 20–40 '
                            'nelle infezioni complicate: in quel caso valutare se mantenere. Nell\'insufficienza '
                            'renale preferire l\'allungamento dell\'intervallo.'},
    'colistin': {'tipo': 'range', 'analita': 'colistina', 'livello': 'Css', 'target': (2, 2.42),
                 'fasce': [(0, 2, 'AUMENTA', +25), (2, 2.42, 'MANTIENI', 0), (2.42, math.inf, 'RIDUCI', -25)],
                 'tox': 2.42, 'tox_txt': 'nefrotossicità', 'tox_fonte': ('colistina', 'tox_colistina'),
                 'target_incluso': False,
                 'tox_nota': 'Cut-off di Css media validato come predittore di nefrotossicità (Horcajada 2016); '
                             'le linee guida sulle polimixine considerano 2 mg/L la massima esposizione '
                             'tollerabile.',
                 'nota': 'Css,avg ≈ valle al giorno 3–4. Target pratico ~2 mg/L (AUCss,24 ~50 mg·h/L).'},
    'dalbavancin': {'tipo': 'range', 'analita': 'dalbavancina', 'livello': 'Cmin', 'target': (DALBA_SOGLIA_DEFAULT, None),
                    'tox_nd': True, 'tox_fonte': ('dalba',),
                    'fasce': [(0, DALBA_SOGLIA_DEFAULT, 'AUMENTA', 0),
                              (DALBA_SOGLIA_DEFAULT, math.inf, 'MANTIENI', 0)],
                    'nota': 'Soglia 16,53 mg/L: fAUC24/MIC ≥ 111,1 (Cojutti 2021) alla MIC 0,25 mg/L '
                            '(breakpoint EUCAST) con frazione libera 0,07; non cambia con la MIC inserita. '
                            'Farmaco a lunga emivita: per la data della prossima dose usare il modulo '
                            'bayesiano (forecast). Sotto target: dose aggiuntiva da 1500 mg (adulto).'},
    # ---------------- AUC ----------------
    # Vancomicina: la MIC non sposta il target. Sotto 1 mg/L la dose non si riduce (Rybak 2020, racc. 5) e
    # a 2 mg/L l'AUC24 necessaria (800) supera la soglia di tossicità (Matsumoto 2022).
    'vancomycin': {'tipo': 'auc', 'analita': 'vancomicina', 'auc': (400, 600), 'tox_auc': 600,
                   'tox_valle': 20, 'tox_valle_ped': 15, 'tox_txt': 'danno renale acuto',
                   'tox_fonte': ('vanco', 'vanco_jp', 'tox_vanco_ci'),
                   'tox_nota': 'AUC24 > 600 mg·h/L e valle ≥ 20 mg/L (sotto i 18 anni valle ≥ 15 mg/L, Rybak 2020); in '
                               'infusione continua corrisponde a una Css oltre 25 mg/L (nefrotossicità osservata '
                               'con Css media 28 mg/L, Chambers 2020).'},
    # Daptomicina: efficacia sul rapporto AUC24/MIC, tossicità sull'AUC24 assoluta (Garreau 2023). Il 939 è
    # un'AUC24 in mg·h/L, non un rapporto.
    'daptomycin': {'tipo': 'auc', 'analita': 'daptomicina', 'auc': (666, 939), 'auc_mic_min': 666, 'tox_valle': 24.3,
                   'tox_auc': 939, 'tox_txt': 'rialzo del CPK e miopatia, polmonite eosinofila',
                   'tox_fonte': ('dapto_cpk', 'dapto_auc'),
                   'tox_nota': 'La valle 24,3 mg/L è di Bhavnani 2010 (3 eventi di rialzo del CPK su 6 sopra '
                               'la soglia e 3 su 102 sotto: odds ratio 33, IC 4,6–237, stima molto incerta); '
                               'l\'AUC24 939 mg·h/L è di Garreau 2023 e non compare in Bhavnani.',
                   'assunto': 'limite superiore 939 mg·h/L: proposto da Garreau 2023, che non ne pubblica la '
                              'derivazione; non compare in Bhavnani 2010, dove la soglia è una Cmin (24,3 mg/L). '
                              'Il limite inferiore 666 corrisponde ad AUC24/MIC 666 alla MIC 1 mg/L.',
                   'nota': 'AUC24/MIC ≥ 666 (S. aureus); E. faecium fAUC/MIC 27–143. '
                           'Per la stima bayesiana usare il modulo dedicato.'},
    # ---------------- aminoglicosidi ----------------
    'gentamicin': {'tipo': 'amino', 'analita': 'gentamicina', 'picco_mic': 8, 'valle_max': 1.0,
                   'valle_tox': 2.0,
                   'assunto': 'non è applicata la soglia di AUC24 > 700 mg·h/L della fonte: la regola usa picco '
                              'e valle.', 'tox_txt': 'nefro/ototossicità', 'tox_fonte': ('genta',)},
    'amikacin': {'tipo': 'amino', 'analita': 'amikacina', 'picco_mic': 8, 'valle_max': 2.5,
                 'valle_tox': 5.0,
                 'assunto': 'obiettivo di valle 2,5 mg/L: valore pragmatico intermedio fra < 1 (Sanford) e < 5 '
                            '(IDSA); la soglia di tossicità 5 mg/L è quella di Duszynska 2013.', 'tox_txt': 'nefro/ototossicità', 'tox_fonte': ('amika',)},
    'tobramycin': {'tipo': 'amino', 'analita': 'tobramicina', 'picco_mic': 10, 'valle_max': 1.0,
                   'valle_tox': 2.0,
                   'assunto': 'soglia di valle 2 mg/L: le fonti danno come obiettivo < 1 mg/L senza pubblicare una '
                              'soglia di tossicità (scelta del servizio). Non è applicata la soglia di AUC24.', 'tox_txt': 'nefrotossicità', 'tox_fonte': ('tobra',)},
    # ---------------- fluorochinoloni ----------------
    'levofloxacin': {'tipo': 'fq', 'analita': 'levofloxacina', 'cmax_mic': 10, 'auc_mic': 125, 'valle_max': 2,
                     'tox_nd': True,
                     'nota': 'Valle > 2 mg/L: distanziare a ogni 36–48 h (tenere comunque < 3 mg/L).'},
    'ciprofloxacin': {'tipo': 'fq', 'analita': 'ciprofloxacina', 'cmax_mic': 10, 'auc_mic': 125, 'valle_max': 2,
                      'tox_nd': True},
    # ---------------- altri ----------------
    'fosfomycin': {'fonte_target': ('fosfo_noel', 'fosfo_lepak'), 'tipo': 'fauc', 'analita': 'fosfomicina', 'fu': 1.0, 'tox_nd': True,
                   'assunto': 'oltre il target di S. aureus (20–75) nessun limite superiore di fAUC24/MIC è '
                              'pubblicato: la regola non propone riduzioni. I target sono quelli della tabella 3 '
                              'di Gatti & Pea 2023 e corrispondono a 1 log di uccisione: S. aureus da un modello '
                              'in vitro (Noel 2020), Enterobacterales e P. aeruginosa dal modello murino di '
                              'Lepak 2017 (per P. aeruginosa il valore di un solo ceppo).',
                   'target_per_gruppo': {'s_aureus': (20, 75), 'enterobacterales': (83.3, None),
                                         'p_aeruginosa': (40.8, None)}},
    'sulfamethoxazole-trimethoprim': {'tipo': 'smx', 'analita': 'cotrimossazolo',
                                      'tmp': (5, 15), 'smx': (100, 200), 'tox_fonte': ('smx',)},
}


# Legame proteico saturabile (un sito di legame, soluzione della legge di azione di massa).
# Cu = ½·[(Ct − Bmax − Kd) + √((Ct − Bmax − Kd)² + 4·Kd·Ct)], con Bmax scalato sull'albumina misurata.
# Serve ai farmaci molto legati e con legame saturabile, dove la frazione libera non è una percentuale
# fissa: cresce con la concentrazione totale e quando l'albumina scende.
LEGAME = {
    'cefazolina': {'bmax': 210.0, 'alb_rif': 39.0, 'exp': 0.571, 'kd': 53.7, 'fonte': 'cefa_binding',
                   'eta': 'da 6 giorni a 15 anni',
                   'txt': "Bmax 210 × (albumina/39)^0,571 mg/L e Kd 53,7 mg/L (De Cock 2017, bambini da 6 "
                          "giorni a 15 anni; gli stessi parametri usati da Salvador 2021 e Rivaud 2025 nel "
                          "bambino critico)"},
    'ceftriaxone': {'bmax': 285.8, 'alb_rif': 45.0, 'exp': 1.0, 'kd': 15.5, 'fonte': 'cef_binding',
                    'eta': 'da 1 giorno a 12 anni',
                    'txt': "Bmax 285,8 × (albumina/45) mg/L e Kd 15,5 mg/L: è l'equazione empirica in vivo di "
                           "Coffey con i siti di legame scalati sull'albumina del paziente (equazione "
                           "disease-adapted di Tang 2026, 517 µmol/L e Kaff 0,0357 L/µmol convertiti con PM "
                           "552,9 g/mol)"},
}


def concentrazione_libera(ct, albumina, chiave):
    """
    Concentrazione libera (mg/L) da quella totale, con il legame saturabile di LEGAME.
    Con albumina None si usa quella di riferimento del modello: il referto lo dichiara.
    Restituisce (C libera, frazione libera, albumina usata, albumina assunta sì/no).
    """
    m = LEGAME[chiave]
    assunta = albumina is None or albumina <= 0
    alb = m['alb_rif'] if assunta else float(albumina)
    bmax = m['bmax'] * (alb / m['alb_rif']) ** m['exp']
    a = ct - bmax - m['kd']
    cu = 0.5 * (a + math.sqrt(a * a + 4 * m['kd'] * ct))
    return cu, (cu / ct if ct else None), alb, assunta


def totale_per_libera(cf, albumina, chiave):
    """Concentrazione totale che dà la libera cf: inverso di concentrazione_libera."""
    m = LEGAME[chiave]
    alb = m['alb_rif'] if (albumina is None or albumina <= 0) else float(albumina)
    bmax = m['bmax'] * (alb / m['alb_rif']) ** m['exp']
    return cf * (1 + bmax / (m['kd'] + cf))


def classifica_fasce(valore, fasce, target_incluso=True):
    """
    Azione e percentuale della fascia che contiene il valore. Le fonti scrivono
    le soglie basse con '<' e quelle alte con '>': fino al target compreso il
    limite superiore è escluso, dal target in su è incluso (Cmin 30 di
    teicoplanina è nel target 15–30, Css 10 × MIC è nella fascia −25%).
    Con target_incluso False il limite alto del target è escluso: serve alla
    colistina, dove la fonte scrive la soglia tossica con '≥' (Horcajada 2016,
    Css media ≥ 2,42 mg/L).
    """
    sopra = False
    for lo, hi, azione, pct in fasce:
        sopra = sopra or azione == 'MANTIENI'
        incluso = sopra and (target_incluso or azione != 'MANTIENI')
        if valore < hi or (incluso and valore == hi):
            return azione, pct
    return fasce[-1][2], fasce[-1][3]


def arrotonda_dose(mg, verso='vicino'):
    """
    Arrotonda una dose giornaliera a un passo clinicamente leggibile.

    verso='giu': arrotonda per difetto, per non superare un tetto di dose.
    """
    if mg is None or mg <= 0:
        return mg
    if mg >= 4000:
        passo = 500
    elif mg >= 2000:
        passo = 250
    elif mg >= 1000:
        # passo di 100 mg (scelta del servizio): lo scarto fra variazione proposta e applicata resta
        # entro il 5%, come nelle altre fasce; con 250 mg un 25% diventerebbe fra il 14% e il 33%.
        passo = 100
    elif mg >= 200:
        passo = 25
    elif mg >= 50:
        passo = 5
    else:
        passo = 1 if mg >= 10 else 0.1
    n = math.floor(mg / passo) if verso == 'giu' else round(mg / passo)
    return n * passo


def auc_da_due_livelli(c1, t1, c2, t2, tau, tinf):
    """
    AUC su un intervallo (Sawchuk-Zaske, 1 cmt): C1 e C2 prelevati in fase di
    eliminazione ai tempi t1 < t2 (h dall'inizio dell'infusione).
    Restituisce (AUC24, Cmax a fine infusione, Cmin a fine intervallo, ke), oppure None se un
    prelievo cade durante l'infusione o i livelli non scendono. La fase di infusione è un trapezio
    lineare: sottostima l'AUC esatta (dose/CL) di meno del 9% con infusioni fino a 2 h.
    """
    if not (c1 > 0 and c2 > 0 and t2 > t1 and t1 >= tinf and tau > 0):
        return None
    ke = math.log(c1 / c2) / (t2 - t1)
    if ke <= 0:
        return None
    cmax = c1 * math.exp(ke * (t1 - tinf))
    cmin = c2 * math.exp(-ke * (tau - t2))
    auc_tau = (cmax + cmin) / 2 * tinf + (cmax - cmin) / ke
    return auc_tau * 24.0 / tau, cmax, cmin, ke


# Errore analitico assunto dei dosaggi: due livelli che differiscono di meno di questa quota non
# sono distinguibili dalla variabilità del metodo, quindi l'emivita che se ne ricava non è stimabile.
# Il valore è una scelta del servizio, non una misura dei metodi in uso al Gaslini.
DIFFERENZA_MINIMA = 0.10


def _nn(x, dec=1):
    """Numero in formato italiano, senza dipendere da ui (che importa Streamlit)."""
    return (f"{x:.{dec}f}".rstrip('0').rstrip('.') if dec else f"{x:.0f}").replace('.', ',')


def coerenza_due_livelli(picco, t1, valle, t2, tau, tinf):
    """
    Controlli di coerenza su una coppia picco-valle, prelevati ai tempi t1 < t2 dall'inizio
    dell'infusione. Restituisce la lista degli avvisi, vuota se la coppia è coerente.

    Sono conseguenze dell'aritmetica del modello a un compartimento con cui l'app ricava AUC ed
    emivita (Sawchuk-Zaske), non giudizi sul farmaco: dicono che i due numeri inseriti non possono
    venire tutti e due dallo stesso intervallo di somministrazione, non che la concentrazione sia
    implausibile per quel paziente. Distinguere una concentrazione plausibile da una improbabile
    richiede un modello di popolazione, che il referto di consulenza non ha.
    """
    out = []
    if picco is None or valle is None or t1 is None or t2 is None:
        return out
    if t2 == t1:
        out.append("i due prelievi sono registrati alla stessa ora: con un solo istante l'emivita non si ricava")
        return out
    if t2 < t1:
        out.append("la valle è registrata prima del picco: controllare le ore dei due prelievi")
        return out
    if t1 < tinf:
        out.append(f"il picco cade durante l'infusione, che dura {_nn(tinf, 2)} h: in salita la concentrazione non "
                   "segue l'eliminazione e l'emivita non si ricava")
        return out
    if picco <= 0 or valle <= 0:
        return out
    if valle >= picco:
        out.append(f"la valle ({_nn(valle, 2)} mg/L) non è più bassa del picco ({_nn(picco, 2)} mg/L) prelevato "
                   f"{_nn(t2 - t1, 2)} h prima: in fase di eliminazione la concentrazione scende, quindi i due "
                   "livelli sono scambiati, prelevati da sedi diverse o riferiti a dosi diverse")
        return out
    if (picco - valle) / picco < DIFFERENZA_MINIMA:
        out.append(f"i due livelli differiscono del {_nn((picco - valle) / picco * 100, 1)}%, meno dell'errore "
                   f"analitico assunto ({_nn(DIFFERENZA_MINIMA * 100, 0)}%): l'emivita che se ne ricava non è "
                   "attendibile, e con essa AUC e dose proposta")
    return out


def descrivi_rene(egfr, eta_anni=None):
    """Sotto i 2 anni il filtrato è fisiologicamente basso: le fasce dell'adulto non si applicano."""
    if egfr is None:
        return None
    if eta_anni is not None and eta_anni < 2:
        return "funzionalità renale stimata, da rapportare ai valori attesi per l'età"
    if egfr < 30:
        return "funzionalità renale gravemente ridotta"
    if egfr < 60:
        return "funzionalità renale ridotta"
    if egfr <= 130:
        return "funzionalità renale nella norma"
    return "clearance renale aumentata (ARC)"


# ------------------------------------------------------------------
# Tempi di ricontrollo (Gatti & Pea 2023, tabelle 1-4, pp. 1043-1046). Dove il testo dell'articolo
# diverge si seguono le tabelle, che separano i reparti. L'app non chiede il reparto: nell'adulto
# l'intervallo copre TI ed ematologia (48 h) e gli altri (72 h).
#   ped, adulto  testo proposto; sotto / sopra: testo se il livello è sotto o sovraesposto
#   ped_assunto  la fonte non dà un tempo pediatrico: si usa quello dell'adulto e il referto lo dichiara
_R_48_72 = "fra 48–72 ore con eventuale nuova consulenza TDM"
_R_48 = "fra 48 ore con eventuale nuova consulenza TDM"
_R_24 = "fra 24 ore con eventuale nuova consulenza TDM"
# La nota ** delle tabelle 1 e 3 anticipa a 24 h dopo una sottoesposizione al primo controllo ('ped_sotto');
# dai controlli successivi vale il tempo ordinario.
_RIC_BETA = {'ped': _R_48, 'adulto': _R_48_72, 'ped_sotto': _R_24, 'aki': _R_24}
_RIC_AZOLI = {'ped': "fra 3–4 giorni (due volte a settimana)", 'adulto': "fra 3–4 giorni (due volte a settimana)",
              'sopra': "fra 24–48 ore con eventuale nuova consulenza TDM"}
RICONTROLLO = {
    'fosfomycin': _RIC_BETA,
    'linezolid': {'ped': _R_48, 'adulto': _R_48},
    'levofloxacin': {'adulto': _R_48_72, 'ped_assunto': True},
    'ciprofloxacin': {'adulto': _R_48_72, 'ped_assunto': True},
    'fluconazole': {'ped': "fra 72 ore con eventuale nuova consulenza TDM", 'adulto': _R_48_72},
    'voriconazole': _RIC_AZOLI,
    'posaconazole': _RIC_AZOLI,
    'isavuconazole': {'ped': "fra 4–7 giorni (una o due volte a settimana)",
                      'adulto': "fra 4–7 giorni (una o due volte a settimana)"},
    'dalbavancin': {'adulto': "fra 20–25 giorni con nuova consulenza TDM", 'ped_assunto': True},
    # Gatti 2022, discussione: rivalutazione ogni 48-72 h; gli antivirali non sono in Gatti & Pea 2023
    'ganciclovir-ganciclovir': {'ped': _R_48_72, 'adulto': _R_48_72},
    'aciclovir': {'ped': _R_48_72, 'adulto': _R_48_72},
}


def chiede_primo_controllo(ag, eta):
    """Il tempo dipende dall'essere al primo controllo solo dove la fonte lo distingue."""
    r = RICONTROLLO.get(ag['id']) or (_RIC_BETA if 'β-lactam' in ag.get('g', '') else {})
    return bool(r.get('ped_sotto')) and eta is not None and eta < 18


def ricontrollo(ag, eta=None, azione=None, tossico=False, aki=False, primo=True):
    """
    Tempo di ricontrollo proposto. Restituisce (testo, assunto): assunto è la riga da dichiarare
    nel referto quando la fonte non dà un tempo per quell'età, altrimenti None.
    'azione' è quella ricavata dal livello, che dice se il paziente è sotto o sovraesposto.
    """
    r = RICONTROLLO.get(ag['id']) or (_RIC_BETA if 'β-lactam' in ag.get('g', '') else None)
    if r is None:
        return "alla prossima occasione utile con nuova consulenza TDM", None
    pediatrico = eta is not None and eta < 18
    if aki and r.get('aki'):
        return r['aki'], None
    if r.get('sopra') and (tossico or azione in ('RIDUCI', 'SOSPENDI')):
        return r['sopra'], None
    if pediatrico and primo and r.get('ped_sotto') and azione == 'AUMENTA':
        return r['ped_sotto'], None
    if pediatrico and r.get('ped_assunto'):
        return r['adulto'], "tempo di ricontrollo dell'adulto, la fonte non ne dà uno pediatrico"
    return r['ped' if pediatrico else 'adulto'], None


# ------------------------------------------------------------------
# Avvertenze del paziente critico (Gatti & Pea 2023, pp. 1040-1041). Non cambiano la dose proposta:
# l'articolo indica la direzione del rischio, non una percentuale.
# Idrofili a eliminazione renale nominati dalla fonte (p. 1040); i beta-lattamici si riconoscono dalla classe.
IDROFILI = {'gentamicin', 'amikacin', 'tobramycin', 'vancomycin', 'teicoplanin', 'daptomycin', 'dalbavancin'}
# Legame proteico > 90%. Daptomicina e teicoplanina sono gli esempi del testo (p. 1040), la dalbavancina ha
# l'ipoalbuminemia grave fra le cause di sottoesposizione in tabella 3. Posaconazolo e isavuconazolo restano
# fuori: il meccanismo descritto è l'aumento della clearance renale della quota libera.
LEGAME_ALTO = {'daptomycin', 'teicoplanin', 'dalbavancin'}
ALBUMINA_GRAVE = 2.5   # g/dL, p. 1040


def idrofilo(ag):
    return 'β-lactam' in ag.get('g', '') or ag['id'] in IDROFILI


# Noel 2020: S. aureus in vitro, sviluppo di resistenza massimo con AUC24/MIC fra 10 e 40. Sotto 20 la
# regola propone già l'aumento, quindi l'avvertenza copre la parte dell'intervallo che è in target.
FOSFO_RESISTENZA = (20, 40)


def avvertenze(ag, azione=None, tossico=False, aki=False, albumina=None, fauc_mic=None, gruppo=None):
    """Righe 'Avvertenza' del referto."""
    out = []
    if aki and idrofilo(ag):
        t = ("danno renale acuto da sepsi insorto da meno di 48 ore: in oltre metà dei pazienti critici la funzione "
             "renale recupera entro 48 ore")
        if tossico or azione in ('RIDUCI', 'SOSPENDI', 'ALLUNGA INTERVALLO'):
            t += (". La riduzione si basa sul livello misurato; rivalutare presto creatinina e livello, perché con il "
                  "recupero renale la dose ridotta può diventare insufficiente")
        else:
            t += ", quindi non ridurre la dose sulla sola creatinina, per non sottoesporre"
        out.append(t)
    if albumina is not None and albumina < ALBUMINA_GRAVE and ag['id'] in LEGAME_ALTO:
        out.append(f"albumina {albumina:.1f}".replace('.', ',') + " g/dL (grave se < 2,5): il farmaco è legato alle "
                   "proteine oltre il 90%, la quota libera e la clearance renale possono aumentare, con rischio di "
                   "sottoesposizione; spesso servono dosi di mantenimento superiori a quelle standard")
    if (ag['id'] == 'fosfomycin' and gruppo == 's_aureus' and fauc_mic is not None
            and FOSFO_RESISTENZA[0] <= fauc_mic <= FOSFO_RESISTENZA[1]):
        out.append(f"fAUC24/MIC pari a {fauc_mic:.0f}, compreso nell'intervallo (10–40) associato al massimo sviluppo "
                   "di resistenza di S. aureus in un singolo studio in vitro (Noel 2020)")
    return out


# ------------------------------------------------------------------
# Bibliografia del referto (verificata su PubMed)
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
    'ecpa_nuovi': ("Gatti M, Cojutti PG, Rinaldi M, et al. Utility of a TDM-guided expert clinical pharmacological advice "
                   "program for optimizing the use of novel beta-lactam/beta-lactamase inhibitor combinations and "
                   "cefiderocol in a tertiary university hospital: an interim analysis. Ther Drug Monit. "
                   "2025;47(6):809-819. doi:10.1097/ftd.0000000000001334"),
    'vanco_jp': ("Matsumoto K, Oda K, Shoji K, et al. Clinical practice guidelines for therapeutic drug monitoring of "
                 "vancomycin in the framework of model-informed precision dosing. Pharmaceutics. 2022;14(3):489. "
                 "doi:10.3390/pharmaceutics14030489"),
    'dapto_auc': ("Garreau R, Pham TT, Bourguignon L, et al. Daptomycin exposure as a risk factor for daptomycin-induced "
                  "eosinophilic pneumonia and muscular toxicity. Clin Infect Dis. 2023;77(10):1372-1380. "
                  "doi:10.1093/cid/ciad386"),
    'teico': ("Hanai Y, Takahashi Y, Niwa T, et al. Clinical practice guidelines for therapeutic drug monitoring of "
              "teicoplanin: a consensus review by the Japanese Society of Chemotherapy and the Japanese Society of "
              "Therapeutic Drug Monitoring. J Antimicrob Chemother. 2022;77(4):869-879. doi:10.1093/jac/dkab499"),
    'colistina': ("Tsuji BT, Pogue JM, Zavascki AP, et al. International consensus guidelines for the optimal use of the "
                  "polymyxins. Pharmacotherapy. 2019;39(1):10-39. doi:10.1002/phar.2209"),
    'tox_colistina': ("Horcajada JP, Sorlí L, Luque S, et al. Validation of a colistin plasma concentration breakpoint as "
                      "a predictor of nephrotoxicity in patients treated with colistin methanesulfonate. Int J "
                      "Antimicrob Agents. 2016;48(6):725-727. doi:10.1016/j.ijantimicag.2016.08.020"),
    'dalba': ("Cojutti PG, Rinaldi M, Gatti M, et al. Usefulness of therapeutic drug monitoring in estimating the duration "
              "of dalbavancin optimal target attainment in staphylococcal osteoarticular infections: a proof-of-concept. "
              "Int J Antimicrob Agents. 2021;58(5):106445. doi:10.1016/j.ijantimicag.2021.106445"),
    'genta': ("Hodiamont CJ, van den Broek AK, de Vroom SL, et al. Clinical pharmacokinetics of gentamicin in various "
              "patient populations and consequences for optimal dosing for Gram-negative infections: an updated review. "
              "Clin Pharmacokinet. 2022;61(8):1075-1094. doi:10.1007/s40262-022-01143-0"),
    'amika': ("Duszynska W, Taccone FS, Hurkacz M, et al. Therapeutic drug monitoring of amikacin in septic patients. "
              "Crit Care. 2013;17(4):R165. doi:10.1186/cc12844"),
    'tobra': ("Harwood KH, Bannister S, Duffull S, et al. Tobramycin pharmacokinetic and pharmacodynamic targets in "
              "people with cystic fibrosis. Br J Clin Pharmacol. 2026;92(9):3017-3026. doi:10.1002/bcp.70637"),
    'smx': ("Leegwater E, Baidjoe L, Wilms EB, et al. Population pharmacokinetics of trimethoprim/sulfamethoxazole: dosage "
            "optimization for patients with renal insufficiency or receiving continuous renal replacement therapy. Clin "
            "Pharmacol Ther. 2025;117(1):184-192. doi:10.1002/cpt.3421"),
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
    'bl_fr': ("Guilhaumou R, Benaboud S, Bennis Y, et al. Optimization of the treatment with beta-lactam "
              "antibiotics in critically ill patients-guidelines from the French Society of Pharmacology and "
              "Therapeutics (Société Française de Pharmacologie et Thérapeutique, SFPT) and the French Society "
              "of Anaesthesia and Intensive Care Medicine (Société Française d'Anesthésie et Réanimation, "
              "SFAR). Crit Care. 2019;23(1):104. doi:10.1186/s13054-019-2378-9"),
    'cefa_binding': ("De Cock PA, Mulla H, Desmet S, et al. Population pharmacokinetics of cefazolin before, "
                     "during and after cardiopulmonary bypass to optimize dosing regimens for children "
                     "undergoing cardiac surgery. J Antimicrob Chemother. 2017;72(3):791-800. "
                     "doi:10.1093/jac/dkw496"),
    'cefa_zeller': ("Zeller V, Durand F, Kitzis MD, et al. Continuous cefazolin infusion to treat bone and "
                    "joint infections: clinical efficacy, feasibility, safety, and serum and bone "
                    "concentrations. Antimicrob Agents Chemother. 2009;53(3):883-887. doi:10.1128/AAC.00389-08"),
    'cefa_ped': ("Salvador E, Oualha M, Bille E, et al. Population pharmacokinetics of cefazolin in critically "
                 "ill children infected with methicillin-sensitive Staphylococcus aureus. Clin Microbiol "
                 "Infect. 2021;27(3):413-419. doi:10.1016/j.cmi.2020.04.022"),
    'cefa_rivaud': ("Rivaud C, Oualha M, Salvador E, et al. Improving cefazolin exposure in critically ill "
                    "children using a population pharmacokinetic model. Br J Clin Pharmacol. "
                    "2025;91(4):981-988. doi:10.1111/bcp.16224"),
    'cef_binding': ("Tang BH, Li QY, Sun J, et al. Machine learning prediction of unbound ceftriaxone "
                    "concentrations in children: capturing developmental changes in protein binding for "
                    "precision dosing. Clin Pharmacol Ther. 2026;120(1):257-266. doi:10.1002/cpt.70309"),
    'cef_leturnier': ("Le Turnier P, Navas D, Garot D, et al. Tolerability of high-dose ceftriaxone in CNS "
                      "infections: a prospective multicentre cohort study. J Antimicrob Chemother. "
                      "2019;74(4):1078-1085. doi:10.1093/jac/dky553"),
    'cef_ped': ("Tang Girdwood S, Dong M, Tang P, et al. Population pharmacokinetic modeling of total and free "
                "ceftriaxone in critically ill children and young adults and Monte Carlo simulations support "
                "twice daily dosing for target attainment. Antimicrob Agents Chemother. 2022;66(1):e0142721. "
                "doi:10.1128/AAC.01427-21"),
    'oxa_neuville': ("Neuville M, El-Helali N, Magalhaes E, et al. Systematic overdosing of oxa- and "
                     "cloxacillin in severe infections treated in ICU: risk factors and side effects. Ann "
                     "Intensive Care. 2017;7(1):34. doi:10.1186/s13613-017-0255-8"),
    'oxa_maraqa': ("Maraqa NF, Gomez MM, Rathore MH, Alvarez AM. Higher occurrence of hepatotoxicity and rash "
                   "in patients treated with oxacillin, compared with those treated with nafcillin and other "
                   "commonly used antimicrobials. Clin Infect Dis. 2002;34(1):50-54. doi:10.1086/338047"),
    'oxa_neo': ("Lee A, Liu C, Tran MT, et al. Population pharmacokinetics and safety of continuous oxacillin "
                "in preterm and term neonates and infants. Antimicrob Agents Chemother. 2026;70(6):e0177725. "
                "doi:10.1128/aac.01777-25"),
    'atm_avi': ("Das S, Riccobene T, Carrothers TJ, et al. Dose selection for aztreonam-avibactam, including "
                "adjustments for renal impairment, for Phase IIa and Phase III evaluation. Eur J Clin "
                "Pharmacol. 2024;80(4):529-543. doi:10.1007/s00228-023-03609-x"),
    'fosfo_noel': ("Noel A, Attwood M, Bowker K, MacGowan A. The pharmacodynamics of fosfomycin against "
                   "Staphylococcus aureus studied in an in vitro model of infection. Int J Antimicrob "
                   "Agents. 2020;56(1):105985. doi:10.1016/j.ijantimicag.2020.105985"),
    'fosfo_lepak': ("Lepak AJ, Zhao M, VanScoy B, et al. In vivo pharmacokinetics and pharmacodynamics of ZTI-01 "
                    "(fosfomycin for injection) in the neutropenic murine thigh infection model against "
                    "Escherichia coli, Klebsiella pneumoniae, and Pseudomonas aeruginosa. Antimicrob Agents "
                    "Chemother. 2017;61(6):e00476-17. doi:10.1128/AAC.00476-17"),
    'eucast': ("EUCAST. Breakpoint tables for interpretation of MICs and zone diameters, version 16.1 "
               "(valida dal 24/06/2026). https://www.eucast.org"),
}


def bibliografia(fid, tipo, ag, empirica=False, avvertenze=()):
    """Voci di bibliografia pertinenti al farmaco e al tipo di regola."""
    voci = []
    if tipo == 'css' or 'ECPA' in (ag.get('tim') or ''):
        # fosfomicina e dalbavancina non sono fra i farmaci di Gatti 2022
        voci += [BIB['ecpa_rev']] if fid in ('fosfomycin', 'dalbavancin') else [BIB['ecpa_cc'], BIB['ecpa_rev']]
    elif avvertenze:
        voci.append(BIB['ecpa_rev'])
    if ((REGOLE.get(fid) or {}).get('fu') and tipo == 'css'
            and not (REGOLE.get(fid) or {}).get('fonte_target')):
        voci.append(BIB['ecpa_nuovi'])
    for k in (REGOLE.get(fid) or {}).get('fonte_target', ()):
        if BIB[k] not in voci:
            voci.append(BIB[k])
    for k in (REGOLE.get(fid) or {}).get('tox_fonte', ()):
        if BIB[k] not in voci:
            voci.append(BIB[k])
    if empirica:
        voci.append(BIB['eucast'])
    return voci


def valle_tossica(regola, pediatrico=False):
    """Soglia di valle delle regole 'auc'; sotto i 18 anni quella pediatrica, se la fonte la dà."""
    return (regola.get('tox_valle_ped') if pediatrico else None) or regola.get('tox_valle')


def valori_assunti(regola):
    """Valori che la fonte non dà e che il referto dichiara (istruzioni del progetto)."""
    return regola.get('assunto')


def soglia_tox(regola, continua, pediatrico=False):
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
        if regola.get('tox_valle') and not continua:      # in infusione continua non c'è una valle
            parti.append(f"{'Cmin' if regola['analita'] == 'daptomicina' else 'valle'} "
                         f"≥ {n(valle_tossica(regola, pediatrico))} mg/L")
        return f"{an}: " + " o ".join(parti) + suf, regola.get('tox_nota')
    if tipo == 'amino':
        return (f"{an} valle > {n(regola['valle_tox'])} mg/L{suf}; obiettivo di valle < {n(regola['valle_max'])} mg/L"), None
    if tipo == 'fq':
        return (f"nessuna soglia di tossicità definita per {an}: si mantiene la valle < {n(regola['valle_max'])} mg/L "
                "per limitare tossicità e resistenze"), regola.get('nota')
    if tipo == 'smx':
        return (f"trimetoprim > {n(regola['tmp'][1])} mg/L; sulfametossazolo > {n(regola['smx'][1])} mg/L "
                "(delirium, iperkaliemia, acidosi, mioclono)"), None
    return (f"nessuna soglia di tossicità validata in letteratura per {an}: sorveglianza clinica"
            + (f" {regola['tox_sorveglianza']}" if regola.get('tox_sorveglianza') else "")), regola.get('tox_nota')

# Target, fasce e soglie dei referti di PIGATO TDM: fonti e scelte

Verifica aggiornata al 29/12/2026. Codice in `pigato_bayes/rules.py` (REGOLE, FASCE_CSS, BIB) e
`pigato_bayes/data/tdm_targets.json`; la valutazione è `referto_page._valuta`.

## Fonti e regole

| Voce | Fonte | Regola applicata |
| --- | --- | --- |
| Beta-lattamici tradizionali, Css/MIC 4–8 con ±25/50% | Gatti 2022, Crit Care 26:178, tab. 1 | sulla concentrazione totale |
| Linezolid, fluorochinoloni, azoli, antivirali | Gatti 2022, tab. 1; Gatti e Pea 2023, tab. 2 e 4 | fasce della fonte |
| Nuovi beta-lattamici, Css/MIC 4–8 | Gatti 2025, Ther Drug Monit 47:809-819, tab. 1 | sulla frazione libera (legame: cefiderocol 58%, vaborbactam 33%, tazobactam 23%, ceftolozano 20%, ceftazidima 10%, avibactam 7%, meropenem 2%) |
| Tazobactam e avibactam, CT 4 mg/L | Gatti 2025, tab. 1; Gatti e Pea 2023, tab. 3 | target congiunto: con l'inibitore sotto CT la dose aumenta del 25% (ceftazidima-avibactam sempre, ceftolozano-tazobactam negli Enterobacterales) |
| Vancomicina, AUC24 400–600 mg·h/L | Rybak 2020, racc. 5; Matsumoto 2022 | il target non si scala sulla MIC |
| Vancomicina, valle tossica | Rybak 2020, racc. 21 | 20 mg/L nell'adulto, 15 sotto i 18 anni; in infusione continua Css > 25 |
| Daptomicina, efficacia | Garreau 2023, Clin Infect Dis 77:1372-1380 | AUC24/MIC ≥ 666 |
| Daptomicina, sicurezza | Garreau 2023; Bhavnani 2010 | AUC24 assoluta > 939 mg·h/L; Cmin ≥ 24,3 mg/L (3 eventi su 6 sopra soglia, 3 su 102 sotto: stima molto incerta) |
| Teicoplanina, Cmin 15–30 e tossicità da 40 mg/L | Hanai 2022, JAC 77:869-879 | trombocitopenia da 40, nefrotossicità da 60 |
| Colistina, Css 2–2,42 mg/L | Tsuji 2019; Horcajada 2016 | la fonte scrive la soglia con "≥", quindi 2,42 è già fuori target |
| Cotrimossazolo, TMP 5–15 e SMX 100–200 mg/L | Leegwater 2025, Clin Pharmacol Ther 117:184-192 | picchi |
| Amikacina, picco/MIC 8 e Cmin tossica 5 mg/L | Duszynska 2013, Crit Care 17:R165 | picco e valle |
| Gentamicina, picco/MIC 8 e valle < 1 mg/L | Hodiamont 2022, Clin Pharmacokinet 61:1075-1094 | picco e valle |
| Tobramicina, picco/MIC 10 e valle < 1 mg/L | Harwood 2026, Br J Clin Pharmacol 92:3017-3026 | picco e valle |
| Fosfomicina, fAUC24/MIC 20–75 / 83,3 / 40,8 | Gatti e Pea 2023, tab. 3; Lepak 2017 | per patogeno; limite superiore solo per *S. aureus* |
| Dalbavancina, Cmin 16,53 mg/L | Cojutti 2021 (fAUC24/MIC 111,1) | alla MIC 0,25 mg/L con frazione libera 0,07 |
| Cefepime, neurotossicità | Lau 2020; Hardi 2025 | Cmin 36 mg/L in intermittente, Css 63 in continua |
| Ceftazidima, 78 mg/L | Vanneste 2024 | evidenza limitata, dichiarata nel referto; Gatti 2025 usa 104 |
| Meropenem 64,2 e piperacillina 361 mg/L (Cmin) | Imani 2017, JAC 72:2891-2897 | soglie al 50% di rischio; la nefrotossicità del meropenem è più probabile oltre 44,45 |
| Piperacillina in continua, 157,2 mg/L | Quinton 2017 | Css |

Le percentuali di aumento e riduzione vengono da Gatti 2022: Gatti e Pea 2023 pubblica solo target
e soglie. Le fonti scrivono le soglie basse con "<" e le alte con ">", quindi il limite superiore di
una fascia è escluso fino al target e incluso dal target in su: Css 8 × MIC e Cmin 30 di
teicoplanina sono nel target.

## Scelte del servizio

| Scelta | Perché |
| --- | --- |
| Aminoglicosidi sopra la soglia di valle: si allunga l'intervallo, la dose non cambia | ridurre la dose abbasserebbe il rapporto picco/MIC |
| Cefepime in continua: 63 mg/L | è l'unico valore ricavato da dati di infusione continua (regressioni di due studi, sensibilità e specificità 60–82%). È una concentrazione associata alla neurotossicità, non un limite di sicurezza; le linee guida francesi danno 35 su quattro casi, e 20 in intermittente su un solo studio |
| Gentamicina: la soglia AUC24 > 700 mg·h/L non è applicata | la regola usa picco e valle |
| Dose giornaliera arrotondata a 100 mg fra 1000 e 2000 mg/die | lo scarto fra variazione proposta e applicata resta entro il 5% |
| Nessuna soglia di tossicità per analogia | se la letteratura non la dà, il referto lo scrive |

## Valori assunti, dichiarati nel referto

| Farmaco | Valore | Perché è assunto |
| --- | --- | --- |
| Daptomicina | AUC24 939 mg·h/L | Garreau 2023 lo propone senza derivazione; non compare in Bhavnani 2010 |
| Isavuconazolo | 5 mg/L | la fonte dà 5,1 come soglia e > 5 come limite di riduzione: si usa 5 per entrambe |
| Amikacina | obiettivo di valle 2,5 mg/L | intermedio fra < 1 (Sanford) e < 5 (IDSA) |
| Tobramicina | valle tossica 2 mg/L | le fonti danno solo l'obiettivo < 1 |
| Fosfomicina | nessun limite superiore fuori da *S. aureus* | nessuno è pubblicato |
| Ceftarolina | fasce dei beta-lattamici | per analogia, nessuna fascia propria pubblicata |

Imani 2017 non dice se le concentrazioni siano totali o libere: le soglie di meropenem e
piperacillina sono confrontate con la concentrazione totale.

## Prova sui casi pubblicati

I sei casi della tabella 1 di Gatti 2022 (Antibiotics 11:1739) passano per `_valuta`: i rapporti
PK/PD coincidono con quelli pubblicati; l'azione proposta coincide in 5 casi su 6 per il
beta-lattamico e in 3 su 6 per la fosfomicina. Nel caso #1 gli autori non applicarono la riduzione
che la loro regola darebbe; nel #2 lasciarono invariata una dose già alta; nei #3 e #5 ridussero la
fosfomicina, per cui non è pubblicato un limite superiore. Le differenze sono dichiarate in
`tests/test_referto.py`.

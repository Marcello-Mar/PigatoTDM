# Target, soglie, ricontrolli e avvertenze dei referti di PIGATO TDM: fonti e scelte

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
| Tobramicina, picco/MIC 10 e valle < 1 mg/L | Harwood 2026, Br J Clin Pharmacol 92:3017-3026 | picco e valle. In fibrosi cistica il picco obiettivo è 20–40 mg/L (e almeno 10 volte la MIC), sia nella TDM bayesiana sia nel referto. La TDM bayesiana riporta anche l'AUC24 a regime accanto all'intervallo 80–120 mg·h/L, che la revisione propone ma dichiara da confermare (26 studi, 11 con l'AUC24, qualità scarsa): non entra nella scelta della dose |
| Fosfomicina, fAUC24/MIC 20–75 / 83,3 / 40,8 | Gatti e Pea 2023, tab. 3; Noel 2020 (*S. aureus*, modello in vitro); Lepak 2017 (Gram-negativi, coscia murina) | per patogeno, a 1 log di uccisione; 83,3 è la media degli Enterobacterales, 40,8 il valore di uno dei due ceppi di *P. aeruginosa* (l'altro 15,6). In Noel 2020 un AUC/MIC di 10–40 favorisce la comparsa di resistenza, soppressa da 250 in su: il target resta 20–75 e fra 20 e 40 il referto riporta un'avvertenza. *S. aureus* e *P. aeruginosa* si scelgono anche senza breakpoint EUCAST, con la MIC misurata; per entrambi EUCAST v16.1 sconsiglia il test di sensibilità e rimanda alla guida sull'uso in associazione |
| Aztreonam-avibactam, aztreonam 60% fT>MIC (8 mg/L) e avibactam 50% fT>2,5 mg/L | Das 2024, Eur J Clin Pharmacol 80:529-543 | nessun aggiustamento sulle concentrazioni: è il target congiunto usato per scegliere le dosi, ricavato in hollow fiber e nella coscia murina |
| Dalbavancina, Cmin 16,53 mg/L | Cojutti 2021 (fAUC24/MIC 111,1) | alla MIC 0,25 mg/L con frazione libera 0,07 |
| Cefepime, neurotossicità | Lau 2020; Hardi 2025 | Cmin 36 mg/L in intermittente, Css 63 in continua |
| Ceftazidima, 78 mg/L | Vanneste 2024 | evidenza limitata, dichiarata nel referto; Gatti 2025 usa 104 |
| Meropenem 64,2 e piperacillina 361 mg/L (Cmin) | Imani 2017, JAC 72:2891-2897 | soglie al 50% di rischio; la nefrotossicità del meropenem è più probabile oltre 44,45 |
| Piperacillina in continua, 157,2 mg/L | Quinton 2017 | Css |
| Cefazolina, ceftriaxone e oxacillina, fCmin o fCss ≥ 4 × MIC | Guilhaumou 2019, Crit Care 23:104 (SFPT/SFAR), tab. 2 | sulla frazione libera, calcolata dalla concentrazione totale |
| Cefazolina e ceftriaxone, 100 mg/L sulla totale | Zeller 2009, AAC 53:883-887; Le Turnier 2019, JAC 74:1078-1085 | evidenza limitata, dichiarata nel referto |

Le percentuali di aumento e riduzione vengono da Gatti 2022: Gatti e Pea 2023 pubblica solo target
e soglie. Le fonti scrivono le soglie basse con "<" e le alte con ">", quindi il limite superiore di
una fascia è escluso fino al target e incluso dal target in su: Css 8 × MIC e Cmin 30 di
teicoplanina sono nel target.

## Frazione libera calcolata dalla concentrazione totale

Il laboratorio dosa la concentrazione totale. Cefazolina e ceftriaxone hanno un legame proteico alto
e saturabile, quindi la quota libera cresce con la concentrazione totale e quando l'albumina scende:
una percentuale fissa sbaglia in entrambe le direzioni. `rules.concentrazione_libera` risolve la
legge di azione di massa a un sito di legame, con `Bmax` scalato sull'albumina del paziente;
`rules.totale_per_libera` è l'inverso. L'albumina si inserisce in g/dL, come la refertano i
laboratori, e il codice la converte in g/L, che è l'unità delle formule. Se manca, il referto usa
l'albumina di riferimento del modello e lo dichiara.

    C_libera = ½ · [ (C_tot − Bmax − Kd) + √( (C_tot − Bmax − Kd)² + 4·Kd·C_tot ) ]

| Molecola | Parametri | Fonte |
| --- | --- | --- |
| Cefazolina | `Bmax = 210 × (albumina/39)^0,571` mg/L, `Kd = 53,7` mg/L | De Cock 2017, JAC 72:791-800, da 6 giorni a 15 anni; stessi parametri in Salvador 2021 e Rivaud 2025 |
| Ceftriaxone | `Bmax = 285,8 × (albumina/45)` mg/L, `Kd = 15,5` mg/L | equazione *disease-adapted* di Tang 2026, Clin Pharmacol Ther 120:257-266 (517 µmol/L e Kaff 0,0357 L/µmol, convertiti con PM 552,9 g/mol) |
| Oxacillina | frazione fissa 10% | nessun modello di legame è pubblicato; è il valore di letteratura di Neuville 2017 e Lee 2026 |

Per la cefazolina non si usa De Cock 2014 (`Bmax = 136 × (albumina/34,5)`, `Kd = 46,5`), costruito
sui soli neonati, perché il modello del 2017 copre tutta l'età pediatrica. Di Tang 2026 non si usa il
modello di apprendimento automatico, più accurato (errore percentuale assoluto medio 28,9% contro
43,1%), perché l'articolo non ne pubblica i coefficienti.

La prova è su Le Turnier 2019, tabella 1: valle totale mediana 52,60 mg/L e libera 3,30 mg/L, mentre
il modello con albumina normale dà 3,24 mg/L, scarto −1,8%. Nel sottogruppo con neurotossicità
(totale 70,00, libera 13,32) il modello dà 4,60 mg/L, un terzo dell'osservato: quei pazienti hanno
insufficienza renale e verosimilmente albumina bassa, che l'articolo non riporta, e con albumina
20 g/L il modello sale a 12,7 mg/L. Lo scarto è dichiarato in
`test_ceftriaxone_riproduce_le_turnier_2019`, non corretto nel codice.

Quel che ne segue al letto del paziente: la frazione libera pediatrica della cefazolina esce 23–37%,
non il 15–20% dell'adulto della tabella, e per una libera di 8 mg/L (4 × MIC 2) servono 35 mg/L
totali con albumina 39 g/L, 29 con albumina 25. Per il ceftriaxone servono 35 mg/L totali con
albumina 45 g/L: i 20 della tabella corrispondono a un'albumina di circa 25 g/L, cioè al paziente
critico su cui la fonte è costruita.

## Scelte del servizio

| Scelta | Perché |
| --- | --- |
| Aminoglicosidi sopra la soglia di valle: si allunga l'intervallo, la dose non cambia | ridurre la dose abbasserebbe il rapporto picco/MIC |
| Cefepime in continua: 63 mg/L | è l'unico valore ricavato da dati di infusione continua (regressioni di due studi, sensibilità e specificità 60–82%). È una concentrazione associata alla neurotossicità, non un limite di sicurezza; le linee guida francesi danno 35 su quattro casi, e 20 in intermittente su un solo studio |
| Gentamicina: la soglia AUC24 > 700 mg·h/L non è applicata | la regola usa picco e valle |
| Dose giornaliera arrotondata a 100 mg fra 1000 e 2000 mg/die | lo scarto fra variazione proposta e applicata resta entro il 5% |
| La frazione libera di cefazolina e ceftriaxone è calcolata dalla totale | il laboratorio dosa solo la totale e il legame è saturabile |
| I limiti superiori di Guilhaumou (cefazolina 80, cloxacillina 50 mg/L) non sono soglie di tossicità | la fonte li ricava da 8 × MIC sulla frazione libera: sono bersagli di efficacia |
| Oxacillina: nessuna soglia, con controllo delle transaminasi | l'epatotossicità non dipende dalla concentrazione ed è frequente in pediatria (22% dei bambini, Maraqa 2002, contro 0% con nafcillina); le valli di Neuville 2017 sono misurate con metodo microbiologico, che comprende i metaboliti attivi |
| Nessuna soglia di tossicità per analogia | se la letteratura non la dà, il referto lo scrive |

## Tempi di ricontrollo

Fonte: Gatti e Pea 2023, tabelle 1–4 (pp. 1043–1046); per ganciclovir e aciclovir, che lì mancano,
Gatti 2022 (ogni 48–72 h).

| Farmaco | Sotto i 18 anni | Adulto |
| --- | --- | --- |
| Beta-lattamici e fosfomicina | 48 h; 24 h se il livello è basso al primo controllo | 48–72 h |
| Beta-lattamici con danno renale acuto da sepsi da meno di 48 h | 24 h | 24 h |
| Linezolid | 48 h | 48 h |
| Levofloxacina, ciprofloxacina | 48–72 h (assunto) | 48–72 h |
| Fluconazolo | 72 h | 48–72 h |
| Voriconazolo, posaconazolo | due volte a settimana; 24–48 h se sovraesposto | come sotto i 18 anni |
| Isavuconazolo | una o due volte a settimana | come sotto i 18 anni |
| Dalbavancina | 20–25 giorni (assunto) | 20–25 giorni |
| Altri | alla prossima occasione utile: la fonte non dà un tempo | come sotto i 18 anni |

| Scelta | Perché |
| --- | --- |
| Dove testo e tabelle dell'articolo divergono (linezolid, voriconazolo, posaconazolo, dalbavancina) valgono le tabelle | separano i reparti |
| Nell'adulto l'intervallo è 48–72 h | l'app non chiede il reparto: 48 h vale per terapia intensiva ed ematologia, 72 h per gli altri |
| Beta-lattamico sottoesposto sotto i 18 anni: 24 h al primo controllo, 48 h dai successivi | la nota delle tabelle 1 e 3 anticipa solo dopo il primo controllo; l'operatore indica nel referto se lo è |

## Avvertenze

Fonte: Gatti e Pea 2023, pp. 1040–1041, e Noel 2020 per la fosfomicina. Le avvertenze non cambiano la dose proposta, perché le fonti
indicano la direzione del rischio e non una percentuale.

| Condizione | Farmaci | Che cosa dice il referto |
| --- | --- | --- |
| Danno renale acuto da sepsi da meno di 48 h | beta-lattamici, aminoglicosidi, vancomicina, teicoplanina, daptomicina, dalbavancina | la funzione renale recupera spesso entro 48 h: non ridurre la dose sulla sola creatinina. Con livello alto la riduzione resta e si chiede di rivalutare presto |
| Albumina sotto 2,5 g/dL | daptomicina, teicoplanina, dalbavancina (legame oltre il 90%) | rischio di sottoesposizione, per l'aumento della quota libera e della clearance renale |
| fAUC24/MIC fra 20 e 40 su *S. aureus* | fosfomicina | intervallo associato in vitro al massimo sviluppo di resistenza (10–40, Noel 2020), in un singolo studio. Sotto 20 il referto propone già l'aumento |

Posaconazolo e isavuconazolo sono molto legati alle proteine ma restano fuori dall'avvertenza
sull'albumina: il meccanismo descritto passa dalla clearance renale. La CRRT ad alta intensità è
indicata fra le cause di sottoesposizione dei beta-lattamici e della fosfomicina (p. 1041, tabelle 1
e 3).

## Valori assunti, dichiarati nel referto

| Farmaco | Valore | Perché è assunto |
| --- | --- | --- |
| Daptomicina | AUC24 939 mg·h/L | Garreau 2023 lo propone senza derivazione; non compare in Bhavnani 2010 |
| Isavuconazolo | 5 mg/L | la fonte dà 5,1 come soglia e > 5 come limite di riduzione: si usa 5 per entrambe |
| Amikacina | obiettivo di valle 2,5 mg/L | intermedio fra < 1 (Sanford) e < 5 (IDSA) |
| Tobramicina | valle tossica 2 mg/L | le fonti danno solo l'obiettivo < 1 |
| Fosfomicina | nessun limite superiore fuori da *S. aureus* | nessuno è pubblicato |
| Levofloxacina, ciprofloxacina, dalbavancina sotto i 18 anni | tempo di ricontrollo dell'adulto | la fonte non ne dà uno pediatrico |
| Ceftarolina | fasce dei beta-lattamici | per analogia, nessuna fascia propria pubblicata |
| Cefazolina, ceftriaxone, oxacillina | fasce dei beta-lattamici | la fonte dà un target e un limite superiore, non percentuali di aggiustamento |
| Oxacillina | target e limite della cloxacillina, frazione libera 10% | Guilhaumou 2019 ha la cloxacillina, non l'oxacillina |
| Cefazolina, ceftriaxone | soglia 100 mg/L sulla totale | nessuna relazione concentrazione-tossicità è pubblicata: per la cefazolina è il limite assunto da Salvador 2021 e Rivaud 2025, che nasce dall'osservazione di Zeller 2009 (nessuna tossicità sotto 100 mg/L, un evento a 127); per il ceftriaxone è la soglia di Le Turnier 2019, odds ratio 4,06 (IC 95% 1,31–12,60) su un esito composito, sensibilità 40% e specificità 85%, non validata nel bambino |

Imani 2017 non dice se le concentrazioni siano totali o libere: le soglie di meropenem e
piperacillina sono confrontate con la concentrazione totale.

## Prova sui casi pubblicati

I sei casi della tabella 1 di Gatti 2022 (Antibiotics 11:1739) passano per `_valuta`: i rapporti
PK/PD coincidono con quelli pubblicati; l'azione proposta coincide in 5 casi su 6 per il
beta-lattamico e in 3 su 6 per la fosfomicina. Nel caso #1 gli autori non applicarono la riduzione
che la loro regola darebbe; nel #2 lasciarono invariata una dose già alta; nei #3 e #5 ridussero la
fosfomicina, per cui non è pubblicato un limite superiore. Le differenze sono dichiarate in
`tests/test_referto.py`.

## Coerenza fra i due livelli

Dove il referto di consulenza lavora su una coppia picco-valle (vancomicina, fluorochinoloni,
aminoglicosidi, beta-lattamici in intermittente), controlla che i due numeri possano venire dallo
stesso intervallo di somministrazione. I controlli sono in `rules.coerenza_due_livelli`.

| Caso | Perché è impossibile |
| --- | --- |
| Valle non più bassa del picco prelevato prima | in fase di eliminazione la concentrazione scende: i livelli sono scambiati, presi da sedi diverse o riferiti a dosi diverse |
| Valle registrata prima del picco | l'ordine dei tempi contraddice le etichette dei due campi |
| Due prelievi alla stessa ora | con un solo istante l'emivita non si ricava |
| Picco prelevato durante l'infusione | in salita la concentrazione non segue l'eliminazione, e la formula di Sawchuk-Zaske non si applica |
| Differenza fra i due livelli sotto il 10% | la differenza è dentro l'errore analitico assunto, quindi l'emivita, l'AUC e la dose proposta che ne derivano non sono attendibili |

Il 10% è una scelta del servizio, dichiarata come tale: non è la precisione misurata dei metodi in
uso al laboratorio del Gaslini. Gli altri quattro casi non hanno soglia, sono contraddizioni
aritmetiche.

Questi controlli dicono che i dati inseriti non stanno insieme, non che una concentrazione sia
improbabile per quel paziente. Per quello serve un modello di popolazione, che la TDM bayesiana ha
per sette farmaci e il referto di consulenza non ha per nessuno dei trentacinque: nel referto la
concentrazione entra in un rapporto con la MIC o con una soglia, senza passare da clearance e volume.
Un limite di plausibilità per farmaco richiederebbe clearance e volume tipici dei ventotto farmaci
non bayesiani, presi dalle rispettive schede tecniche.

Sui 153 casi di prova del referto, che usano coppie realistiche, nessun controllo scatta.

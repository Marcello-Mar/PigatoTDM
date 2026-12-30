# Fonti, aggiustamenti e semplificazioni di PIGATO TDM

Da dove vengono i dati, che cosa è stato scelto e perché. I dettagli voce per voce stanno nei
documenti collegati.

## Da dove vengono i dati

| Parte | Fonte | Dettaglio |
| --- | --- | --- |
| Modelli di popolazione della stima bayesiana | gli articoli originali, uno per modello; per la dalbavancina pediatrica il modello Mariani (Gaslini, non pubblicato) | testo `VERIFICA` in `pigato_bayes/models.py`, mostrato nell'app in "Modelli e verifica delle fonti" |
| Target, fasce di aggiustamento, soglie, tempi di ricontrollo e avvertenze dei referti | Gatti 2022 e 2025, Gatti e Pea 2023, linee guida per singolo farmaco | [regole-referti.md](fonti/regole-referti.md) |
| Funzione renale, massa magra, superficie corporea, AUC da due livelli | gli articoli originali di ogni formula | [formule-renali.md](fonti/formule-renali.md) |
| Breakpoint | EUCAST v16.1, foglio xlsx ufficiale | [breakpoint-penetrazioni.md](fonti/breakpoint-penetrazioni.md) |
| Penetrazione nei tessuti | 231 voci con i riferimenti nella scheda; 34 lette sulla fonte per esteso, fra cui tutte e 21 quelle di cefazolina, ceftriaxone e oxacillina | [breakpoint-penetrazioni.md](fonti/breakpoint-penetrazioni.md) |
| Dose massima proponibile nella stima bayesiana e nel referto di consulenza | le dosi più alte delle schede PIGATO, per farmaco ed età | [tetti-di-dose.md](fonti/tetti-di-dose.md) |
| Verifica del calcolo | mapbayr e mrgsolve in R, 100 casi | [verifica/LEGGIMI.md](../verifica/LEGGIMI.md) |

Le librerie di modelli (per esempio nlmixr2lib) valgono come controllo incrociato, mai come fonte.

## Aggiustamenti scelti

| Aggiustamento | Perché |
| --- | --- |
| Ciprofloxacina, adulto (Forrest): volume periferico 1,05 L/kg al posto dello 0,51 stampato | lo 0,51 non si concilia con emivita e volumi dello stesso articolo; 1,05 sì |
| Daptomicina, adulto (Soraluce): 0,123 dell'errore residuo letto come varianza | lo indicano i grafici dell'articolo |
| Daptomicina sotto i 18 anni: correzione renale continua di Dvorchik, rapportata all'eGFR atteso per l'età (Rhodin) | nessun popPK pediatrico ha una covariata renale, e nel lattante un filtrato basso è fisiologico |
| Ciprofloxacina, Hirt: eGFR con la formula di Schwartz del 1976 | è la scala su cui il modello è costruito |
| Ceftriaxone, Hartman: eGFR con l'equazione di Schwartz 2012 sulla sola creatinina | è la scala su cui il modello è costruito |
| Ceftriaxone, Hartman: IIV ed errore residuo della Tabella 2 letti come varianze | con 0,135 e 0,427 come SD la matrice a blocco CL–V1 non sarebbe definita positiva, e la PTA pubblicata non si riprodurrebbe |
| Ceftriaxone: l'albumina è obbligatoria in TDM bayesiana e nel referto di consulenza, nessun valore assunto | fra la mediana PICU di Hartman (2,7 g/dL) e l'albumina di riferimento di Tang (4,5 g/dL) la totale che raggiunge il bersaglio cambia di 1,6 volte, e con essa la dose proposta |
| Ceftriaxone: la libera viene dall'equazione di legame dell'app (Tang 2026), non da quella interna al modello di Hartman | Tang è validata su 176 coppie totale/libera pediatriche, Hartman stima Bmax e Kd su 43 sole valli e la dichiara imprecisa; il legame non entra nella stima, tutta sulla totale |
| Nuovi beta-lattamici: rapporto Css/MIC sulla frazione libera | così è definito il target nella fonte |
| Vancomicina: AUC24 400–600 a qualunque MIC | nessun dato sostiene una dose più bassa con MIC sotto 1 mg/L |
| Dalbavancina: soglia unica 16,53 mg/L in forecast e referto | fAUC24/MIC 111,1 alla MIC 0,25 mg/L, breakpoint EUCAST |
| Beta-lattamico sottoesposto sotto i 18 anni: ricontrollo a 24 h al primo controllo, a 48 h dai successivi | Gatti e Pea 2023 anticipano solo dopo il primo controllo |
| Livello basso con quota renale sopra l'80% e filtrato oltre il 30% dell'atteso: l'avviso cita la clearance renale aumentata | il fattore renale della clearance attesa è limitato al valore fisiologico, quindi una concentrazione bassa reale non è distinguibile da un errore |
| Sotto l'anno di vita senza filtrato o senza i dati per l'eGFR atteso: l'avviso dichiara che la maturazione renale non è applicata | la clearance resta quella dell'adulto scalata sul peso, e nel lattante la maturazione è la correzione che pesa di più |
| Referto di consulenza, concentrazione fuori da quanto la dose può dare: avviso con spunta obbligatoria | clearance e volume tipici dalle schede tecniche dei 28 farmaci (docs/fonti/pk-attesa-referto.md), fatti variare di 4 e 3 volte; niente controllo in depurazione extrarenale, solo limite superiore con emivita oltre 12 h, nessun valore atteso per voriconazolo e colistimetato |
| Referto di consulenza, coppia picco-valle che non può venire dallo stesso intervallo: avviso con spunta obbligatoria | contraddizioni aritmetiche del modello a un compartimento (valle non più bassa del picco, prelievi invertiti o simultanei, picco durante l'infusione) più la differenza sotto il 10%, assunta come errore analitico. Non dice se una concentrazione sia improbabile: senza modello di popolazione il referto non può |
| Dose oltre il massimo delle schede PIGATO per quel farmaco e quell'età: avviso di uscita dalla scheda tecnica, dose invariata | la dose la decide il clinico; l'avviso chiede una spunta, così non può essere ignorato, e il referto non si vede finché non è spuntato |
| Azoli: l'avviso aggiunge l'aumento guidato dal TDM (voriconazolo e posaconazolo fino al doppio della dose giornaliera) | Gatti 2022 non pubblica dosi massime, e il suo aumento esce dalla scheda tecnica per disegno |
| Stima bayesiana con un parametro o un livello oltre 3 deviazioni standard dal modello: avviso che nomina il valore, con spunta obbligatoria, dose invariata | un campione sbagliato gonfia volume e clearance e fa salire la dose, ma la decisione resta a chi legge. La soglia è una scelta del servizio: su 3285 pazienti simulati dai modelli scatta senza motivo in 1 caso. Una valle isolata troppo bassa può non essere riconosciuta |
| Fosfomicina su *S. aureus*: minimo del target a 20, avvertenza fra 20 e 40 (scelta di Marcello) | 10–40 è l'intervallo di massimo sviluppo di resistenza in un solo studio in vitro (Noel 2020) |
| Danno renale acuto da sepsi da meno di 48 h e albumina sotto 2,5 g/dL: avvertenza, dose invariata | la fonte indica la direzione del rischio, non una percentuale |
| Cefazolina e ceftriaxone: frazione libera calcolata dalla concentrazione totale, con legame saturabile e albumina del paziente | il laboratorio dosa solo la totale e una percentuale fissa sbaglia in entrambe le direzioni |
| Dove EUCAST non pubblica un breakpoint di MIC (stafilococchi con cefazolina, ceftriaxone e oxacillina): MIC empirica dall'ECOFF | la sensibilità si deduce dalla cefoxitina; il referto dichiara che è un ECOFF |
| Penetrazione: ogni Kp dichiara la sua base, totale/totale o libero/libero, e la matrice in cui è misurato | le fonti mescolano rapporti liberi e totali; dove la fonte pubblica il rapporto contro il plasma non legato il dataset tiene quel valore invece di convertirlo |
| Penetrazione: in liquor, ELF e dialisato la quota libera al sito è la concentrazione misurata, senza applicare la frazione libera del plasma | in quei liquidi le proteine sono trascurabili e il farmaco è già libero; applicare di nuovo fu lo sottostimerebbe di 1/fu. Negli omogenati di tessuto la correzione resta |
| Breakpoint PK/PD non specie-correlati esclusi | EUCAST li ha tolti dalle tabelle cliniche |

## Semplificazioni e loro effetto

| Semplificazione | Effetto |
| --- | --- |
| Daptomicina pediatrica in un solo compartimento, con il Vss pubblicato | AUC invariata; sotto i 12 anni la valle può essere sottostimata |
| Lim: clearance durante la seduta di emodialisi non modellata | somministrare dopo la seduta |
| Rajagopalan: correlazioni fra parametri non modellate | la stima usa omega indipendenti |
| Cojutti: clearance intercompartimentale fissa | non è identificabile con pochi prelievi |
| Modello Mariani: V3 fisso | dai livelli del paziente si stimano solo CL e V1 |
| Tempo di ricontrollo senza chiedere il reparto | nell'adulto si propone l'intervallo 48–72 h, che copre tutti i reparti |
| AUC da due livelli: infusione come trapezio lineare | sottostima fino all'8,5% con infusioni fino a 2 h |

## Valori assunti

I valori che la fonte non dà sono elencati nel testo `VERIFICA` (modelli) e nelle sezioni "Valori
assunti" dei documenti collegati. Quelli dei modelli e delle regole sono dichiarati anche nel referto.

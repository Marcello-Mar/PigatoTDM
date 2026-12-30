# Clearance e volume attesi nel referto di consulenza

Il referto di consulenza non ha un modello di popolazione: la concentrazione misurata entra
direttamente in un rapporto con la MIC o con una soglia. Per dire se una concentrazione possa venire
da quella dose servono quindi due numeri per farmaco, la clearance e il volume di distribuzione, che
stanno in `models.PK_ATTESA` e vengono dalla scheda tecnica. Sono i valori tipici di una popolazione,
senza variabilità individuale stimata: bastano a riconoscere un errore di un ordine di grandezza, non
a stimare la dose, che resta compito della TDM bayesiana per i sette farmaci che ne hanno un modello.

## Come si usa

Con la clearance e il volume attesi, l'app calcola a un compartimento, allo stato stazionario, la
concentrazione che quella dose dà, e la fa variare: la clearance di 4 volte in più e in meno, il
volume di 3. Se la concentrazione misurata sta fuori dall'intervallo così ottenuto, avvisa.

Il fattore 4 sulla clearance è una scelta del servizio: nelle analisi di popolazione degli
antibiotici la variabilità fra individui ha un coefficiente di variazione del 30-60%, e con il 50% su
scala logaritmica tre deviazioni standard valgono un fattore 4, la stessa soglia dei livelli fuori
dalla popolazione nella TDM bayesiana. Il fattore 3 sul volume corrisponde a un coefficiente del 35%.
In infusione continua la concentrazione dipende dalla sola clearance, quindi l'intervallo è
esattamente da un quarto a quattro volte la Css attesa.

Tre condizioni tolgono l'avviso, perché renderebbero il confronto arbitrario:

- **Depurazione extrarenale in corso** (CRRT, emodialisi, dialisi peritoneale): la clearance del
  circuito non è nella scheda tecnica e cambia con la membrana e i flussi.
- **Emivita attesa oltre 12 ore**: lo stato stazionario arriva dopo giorni, quindi una concentrazione
  più bassa dell'attesa è normale ai primi controlli. Resta il solo limite superiore, perché
  accumulare oltre l'equilibrio non è possibile. Riguarda teicoplanina, azoli, cotrimossazolo.
- **Dose in unità diverse dai milligrammi**: il colistimetato si dosa in MUI e la scheda non dà un
  atteso in quell'unità.

La quota eliminata immodificata per via renale, dove la scheda la dichiara, segue il filtrato
stimato: senza questa correzione la concentrazione di un paziente anurico sembrerebbe impossibile.
Per il meropenem, che ha il 70% renale, con filtrato quasi nullo la clearance attesa scende al 30%.

Sotto i 18 anni si usa la clearance pediatrica pubblicata dove c'è, altrimenti si scala quella
dell'adulto con l'allometria (esponente 0,75), e il referto lo dichiara.

## I valori, farmaco per farmaco

Clearance in L/h/kg, volume in L/kg. Dove la scheda dà il valore assoluto dell'adulto, la
normalizzazione è su 70 kg. Fra parentesi il componente a cui il dato si riferisce nelle
associazioni, lo stesso su cui è dosata la terapia.

| Farmaco | CL adulto | V | CL bambino | Quota renale | Fonte |
| --- | --- | --- | --- | --- | --- |
| Meropenem | 0,21 | 0,25 | 0,35 | 70% | SmPC meropenem 1 g (eMC 5067) § 5.2 |
| Meropenem-vaborbactam (meropenem) | 0,21 | 0,38 | 0,35 | 70% | USPI VABOMERE (DailyMed e237fd0f) § 12.3, tab. 4 |
| Piperacillina-tazobactam (piperacillina) | 0,24 | 0,243 | 0,338 | 68% | SmPC piperacillina-tazobactam (eMC 8757) § 5.2 |
| Ceftazidima | 0,099 | 0,27 | allometria | 85% | USPI ceftazidime (DailyMed 112c5457) § Clinical Pharmacology |
| Ceftazidima-avibactam (ceftazidima) | 0,098 | 0,25 | allometria | 85% | USPI AVYCAZ (DailyMed d9c2803f) § 12.3, tab. 14 |
| Cefepime | 0,103 | 0,26 | allometria | 85% | USPI cefepime (DailyMed de477f37) § 12.3, tab. 7 |
| Cefazolina | 0,051 | 0,13 | allometria | 75% | USPI cefazolin (DailyMed 197d5702) § Clinical Pharmacology |
| Ceftarolina | 0,137 | 0,29 | allometria | — | USPI Teflaro (DailyMed 3ecde48b) § 12.3, tab. 8 |
| Ceftobiprolo | 0,071 | 0,257 | allometria | 83% | USPI ZEVTERA (DailyMed 2bd685df) § 12.3, tab. 11 |
| Ceftolozano-tazobactam (ceftolozano) | 0,077 | 0,19 | allometria | — | USPI ZERBAXA (DailyMed 70ac1d90) § 12.3, tab. 10 |
| Cefiderocol | 0,074 | 0,257 | allometria | 91% | USPI FETROJA (DailyMed 75c0c785) § 12.3, tab. 6 |
| Aztreonam-avibactam (aztreonam) | 0,146 | 0,306 | allometria | 70% | USPI EMBLAVEO (DailyMed be1a6c99) § 12.3, tab. 6 |
| Ampicillina | 0,15 | 0,22 | allometria | 80% | USPI UNASYN (DailyMed 155c7ec0) § Clinical Pharmacology |
| Ampicillina-sulbactam (ampicillina) | 0,15 | 0,22 | allometria | 80% | USPI UNASYN (DailyMed 155c7ec0) § Clinical Pharmacology |
| Oxacillina | 0,23 | 0,17 | allometria | — | USPI oxacillin (DailyMed 4972ec74) § Clinical Pharmacology |
| Vancomicina | 0,058 | 0,36 | allometria | 75% | USPI vancomycin (DailyMed 7125a7f5) § Clinical Pharmacology |
| Teicoplanina | 0,0053 | 1 | allometria | 80% | SmPC teicoplanina 200 mg (eMC 102415) § 5.2 |
| Linezolid | 0,105 | 0,64 | allometria | — | USPI linezolid (DailyMed 870c9600) § 12.3, tab. 8 |
| Levofloxacina | 0,15 | 1,33 | allometria | — | USPI levofloxacin (DailyMed 067e260c) § 12.3, tab. 8 |
| Fosfomicina | 0,104 | 0,3 | allometria | 85% | SmPC Fomicyt 40 mg/ml (eMC 100356) § 5.2 |
| Fluconazolo | 0,016 | 0,6 | allometria | — | USPI fluconazole (DailyMed 62bd55be) § Pharmacokinetics, tab. 1 |
| Voriconazolo | — | 4,6 | allometria | — | USPI voriconazole (DailyMed 4cbac6ad) § 12.3, tab. 12 |
| Posaconazolo | 0,097 | 3,3 | allometria | — | USPI posaconazole injection (DailyMed 52d9d29e) § 12.3, tab. 19 |
| Isavuconazolo | 0,029 | 6,4 | allometria | — | USPI CRESEMBA (DailyMed 8f7f73b8) § 12.3 |
| Ganciclovir | 0,211 | 0,74 | allometria | 91% | USPI ganciclovir (DailyMed 87afd103) § 12.3 |
| Aciclovir | 0,306 | 1,1 | 0,6 | 76% | USPI acyclovir sodium (DailyMed 23a7cf9e) § Pharmacokinetics, tab. 2-3 |
| Cotrimossazolo (trimetoprim) | 0,11 | 1,43 | allometria | — | USPI sulfamethoxazole-trimethoprim (DailyMed ede74118) § Clinical Pharmacology |
| Colistimetato | — | — | allometria | — | SmPC Colobreathe (eMC 15872) § 5.2, che riguarda la via inalatoria |
## Valori ricavati invece che letti

Molte schede non pubblicano clearance e volume insieme. Dove manca uno dei due, è ricavato dagli
altri parametri della stessa scheda con il modello a un compartimento (CL = V × ln2 / t½, oppure
CL = dose / AUC, oppure V dal picco dopo bolo), e il referto lo dichiara accanto alla fonte. I
calcoli sono:

- volume da clearance ed emivita: meropenem-vaborbactam, ceftazidima, posaconazolo, aciclovir;
- clearance da volume ed emivita: piperacillina, teicoplanina, fosfomicina;
- clearance dall'AUC: ceftolozano, fluconazolo, isavuconazolo;
- clearance dalla Css di un'infusione costante: cefazolina, trimetoprim;
- clearance e volume da picco ed emivita: ampicillina, ampicillina-sulbactam, oxacillina.

## Due farmaci senza valore atteso

- **Voriconazolo**: la cinetica non è lineare per saturazione del metabolismo, e la scheda mostra
  l'AUC salire di 2,5 volte passando da 3 a 4 mg/kg ogni 12 ore. Una clearance attesa non esiste;
  resta il volume, 4,6 L/kg, che il controllo da solo non usa.
- **Colistimetato**: è un profarmaco e il livello misurato è la colistina formata. La scheda del
  preparato endovenoso non pubblica la conversione.

Per tutti e due il referto non fa il controllo e lo dichiara.

## Aztreonam-avibactam

La scheda pubblica clearance e volume dell'aztreonam, quindi il controllo c'è. Il tetto di dose
invece manca sotto i 18 anni, perché le schede PIGATO non danno una dose pediatrica.

## Quando scatta e quando no

Sui 157 casi di prova del referto, che usano concentrazioni a target su tutti e 35 i farmaci,
l'avviso non scatta mai. Scatta su un errore di un fattore 10, come una Css di meropenem di
0,4 mg/L con 6 g al giorno. Un paziente vero lo fa scattare solo se la sua clearance si discosta
oltre quattro volte da quella attesa per la sua età e il suo filtrato.

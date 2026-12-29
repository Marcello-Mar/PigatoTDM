# Cefazolina, ceftriaxone e oxacillina nei referti TDM

Regola, fonte e motivo di ogni valore aggiunto. Le tre molecole non erano nei referti
perché Gatti e Pea non le trattano: i target vengono quindi dalle linee guida francesi
sui beta-lattamici, che sono l'unica fonte che le copre tutte e tre.

## Fonte dei target

Guilhaumou R, et al. *Crit Care* 2019;23:104 (SFPT/SFAR), tabella 2. Riferita all'adulto
critico. Dà, per ogni beta-lattamico, la frazione libera tipica, il target `fCmin o fCss
≥ 4 × MIC`, un limite superiore sulla concentrazione **totale** e la MIC di riferimento da
usare in terapia empirica (ECOFF).

| Molecola | Target totale della fonte | MIC di riferimento | Frazione libera della fonte |
|---|---|---|---|
| Cefazolina | Cmin o Css 40–80 mg/L | 2 (ECOFF *S. aureus*) | 15–20% |
| Ceftriaxone | Cmin 20–100 mg/L | 0,5 (ECOFF *E. cloacae*) | 10% |
| Cloxacillina | Cmin o Css 20–50 mg/L | 0,5 (ECOFF *S. aureus*) | 10% |

L'oxacillina non è in tabella: c'è la cloxacillina. L'applicazione all'oxacillina è
dichiarata come valore assunto nel referto.

Gli intervalli della tabella non sono intervalli di sicurezza: la fonte li ricava da
`4–8 × MIC` sulla frazione libera, dividendo per la frazione libera tipica. Il limite
superiore è quindi un bersaglio di efficacia, non una soglia di tossicità, tranne che per
il ceftriaxone (sotto). Scelta di Marcello del 29/12/2026: 80 e 50 non vanno chiamati
soglie di tossicità.

## Perché la frazione libera non è una percentuale fissa

Il laboratorio dosa solo la concentrazione totale. Cefazolina e ceftriaxone hanno un
legame proteico alto e **saturabile**: la frazione libera cresce con la concentrazione
totale e quando l'albumina scende. Una percentuale fissa sbaglia in entrambe le direzioni.

`rules.concentrazione_libera` risolve la legge di azione di massa a un sito di legame:

    C_libera = ½ · [ (C_tot − Bmax − Kd) + √( (C_tot − Bmax − Kd)² + 4·Kd·C_tot ) ]

con `Bmax` scalato sull'albumina misurata. `rules.totale_per_libera` è l'inverso.

- **Cefazolina**, `Bmax = 210 × (albumina/39)^0,571` mg/L, `Kd = 53,7` mg/L: De Cock 2017
  (*J Antimicrob Chemother* 72:791-800), bambini da 6 giorni a 15 anni. Sono gli stessi
  parametri usati da Salvador 2021 e Rivaud 2025 nel bambino critico. De Cock 2014
  (*J Antimicrob Chemother* 69:1330-1338) dà `Bmax = 136 × (albumina/34,5)`, `Kd = 46,5`
  sui soli neonati: non usato, perché il modello del 2017 copre tutta l'età pediatrica.
- L'albumina si inserisce in g/dL nella pagina del referto, come la refertano i
  laboratori; il codice la converte in g/L, che è l'unità di queste formule.
- **Ceftriaxone**, `Bmax = 285,8 × (albumina/45)` mg/L, `Kd = 15,5` mg/L: equazione
  empirica in vivo di Coffey con i siti di legame scalati sull'albumina del paziente,
  cioè l'equazione *disease-adapted* di Tang 2026 (*Clin Pharmacol Ther* 120:256-264),
  517 µmol/L e Kaff 0,0357 L/µmol convertiti con PM 552,9 g/mol come fa l'articolo.
  Tang 2026 propone anche un modello di apprendimento automatico, più accurato
  (errore percentuale assoluto medio 28,9% contro 43,1%): non è implementabile qui,
  perché l'articolo non ne pubblica i coefficienti.
- **Oxacillina**: nessun modello di legame pubblicato. Frazione fissa 10%, il valore di
  letteratura usato da Lee 2026 nei neonati e da Neuville 2017 negli adulti. Dichiarato
  come valore assunto: sottostima la quota libera quando l'albumina è bassa.

Con albumina mancante il referto usa l'albumina di riferimento del modello e lo dichiara.

### Prova su un risultato pubblicato

Le Turnier 2019, tabella 1, intera coorte: valle totale mediana 52,60 mg/L e libera
mediana 3,30 mg/L. Il modello, con albumina normale, dà **3,24 mg/L**, scarto −1,8%.

Nel sottogruppo con neurotossicità (totale 70,00, libera 13,32) il modello dà 4,60 mg/L,
un terzo dell'osservato. Quei pazienti avevano insufficienza renale e, verosimilmente,
albumina bassa, che l'articolo non riporta: con albumina 20 g/L il modello sale a 12,7
mg/L. Lo scarto è dichiarato nel test `test_ceftriaxone_riproduce_le_turnier_2019`, non
corretto nel codice.

### Conseguenza pratica

La frazione libera pediatrica della cefazolina calcolata dal modello è 23–37%, non il
15–20% dell'adulto della tabella. Per una libera di 8 mg/L (4 × MIC 2) servono 35 mg/L
totali con albumina 39 g/L e 29 con albumina 25. Per il ceftriaxone servono 35 mg/L
totali con albumina 45 g/L, non i 20 della tabella: i 20 corrispondono a un'albumina di
circa 25 g/L, cioè al paziente critico su cui la fonte è costruita.

## Soglie di tossicità

- **Cefazolina, 100 mg/L sulla totale, evidenza limitata.** Nessuna soglia è ricavata da
  una relazione concentrazione-tossicità. Il 100 è il limite assunto da Salvador 2021 e
  Rivaud 2025 nel bambino critico, e nasce dall'osservazione di Zeller 2009
  (*Antimicrob Agents Chemother* 53:883-887): nessuna tossicità sotto i 100 mg/L in
  infusione continua, un evento avverso a 127 mg/L. Il target di Zeller era 40–70 mg/L.
  Dichiarato come assunto.
- **Ceftriaxone, 100 mg/L sulla valle totale, evidenza limitata.** Le Turnier 2019
  (*J Antimicrob Chemother* 74:1078-1085), 196 adulti trattati ad alte dosi per infezione
  del SNC: oltre i 100 mg/L l'odds ratio degli eventi avversi da ceftriaxone è 4,06
  (IC 95% 1,31–12,60), con sensibilità 40% e specificità 85%. È una soglia scelta per
  l'alta specificità, su un esito composito e non sulla sola neurotossicità, e non è
  validata nel bambino.
- **Oxacillina, nessuna soglia validata.** Neuville 2017 (*Ann Intensive Care* 7:34): 62
  adulti critici, gli undici con eventi neurologici avevano valli totali fra 97 e 302
  mg/L, misurate però con metodo microbiologico, che comprende i metaboliti attivi. Il
  referto dichiara l'assenza di soglia e aggiunge il controllo delle transaminasi:
  l'epatotossicità dell'oxacillina non dipende dalla concentrazione e in pediatria è
  frequente (22% dei bambini in terapia parenterale domiciliare, Maraqa 2002,
  *Clin Infect Dis* 34:50-54, contro lo 0% con nafcillina).

## Fasce di aggiustamento

Le fonti delle tre molecole non pubblicano percentuali di aumento o riduzione. Sono
applicate le fasce ECPA dei beta-lattamici (Gatti 2022, tabella 1), come già si fa per la
ceftarolina, e la cosa è dichiarata fra i valori assunti di ciascuna regola. Il rapporto
con la MIC è calcolato sulla frazione libera, come vuole la fonte del target.

## Breakpoint EUCAST v16.1

Dal foglio ufficiale in `/mnt/project-files/v_16.1_Breakpoint_Tables.xlsx`.

**Stafilococchi, tutte e tre le molecole: EUCAST non pubblica breakpoint di MIC.** La
sensibilità si deduce dalla cefoxitina; se cefazolina o ceftriaxone vengono refertati su
stafilococchi meticillino-sensibili, vanno refertati come «sensibili, esposizione
aumentata» (I). Le voci sono quindi inserite con S e R nulli e, in terapia empirica, il
referto usa l'ECOFF della fonte dei target (cefazolina 2, ceftriaxone 0,5, oxacillina 0,5
mg/L), dichiarandolo come ECOFF e non come breakpoint. Stessa cosa per gli streptococchi
A, B, C, G, dove la sensibilità si deduce dalla penicillina e nessun ECOFF è nella fonte:
lì non c'è MIC predefinita.

Voci numeriche inserite:

| Molecola | Gruppo | S ≤ | R > | Nota |
|---|---|---|---|---|
| Cefazolina | Enterobacterales | 0,001 | 4 | Solo infezioni di origine urinaria, *E. coli* e *Klebsiella* spp. escluso *K. aerogenes*; nessuna categoria S |
| Ceftriaxone | Enterobacterales | 1 | 2 | Meningite: R > 1 |
| Ceftriaxone | *S. pneumoniae* | 0,5 | 2 | Endocardite e meningite: R > 0,5 |
| Ceftriaxone | Streptococchi viridanti | 0,5 | 0,5 | |
| Ceftriaxone | *H. influenzae* | 0,125 | 0,125 | |

Le voci di *N. gonorrhoeae*, *N. meningitidis*, *M. catarrhalis* e *K. kingae* del foglio
EUCAST non sono state inserite: quei gruppi non esistono nel dataset dell'app.

## Penetrazione tissutale

Il dataset delle penetrazioni non contiene queste tre molecole. Il referto lo dichiara
("nessun dato di penetrazione nel dataset PIGATO per questa molecola") e la decisione
resta sul rapporto plasmatico. Da colmare in un lavoro separato.

## Ricontrollo

Primo prelievo a 24–48 ore dall'inizio e dopo ogni cambio di dose (Guilhaumou 2019, R4.4),
che è il comportamento già predefinito dell'app per i beta-lattamici.

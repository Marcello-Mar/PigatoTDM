# Clearance e volume attesi dei 28 farmaci non bayesiani del referto

Estrazioni verbatim dalle schede tecniche, per il controllo di plausibilità dei livelli nel referto
di consulenza. CL normalizzata a L/h/kg (70 kg dove la scheda dà il valore assoluto dell'adulto),
V in L/kg.

## meropenem
Fonte: SmPC "Meropenem 1 g powder for solution" (eMC 5067) § 5.2.
- Adulto: V medio 0,25 L/kg (11-27 L); CL 287 mL/min a 250 mg, 205 mL/min a 2 g
  => 12,3-17,2 L/h, su 70 kg 0,18-0,25 L/h/kg. Emivita ~1 h.
- Post-chirurgici (12 pazienti, 1 g q8h): V 27 L, cioè 0,39 L/kg.
- Pediatria: CL 5,8 mL/min/kg (6-12 anni), 6,2 (2-5 anni), 5,3 (6-23 mesi), 4,3 (2-5 mesi)
  => 0,35 / 0,37 / 0,32 / 0,26 L/h/kg.
- Insufficienza renale: AUC ×2,4 (CrCl 33-74), ×5 (4-23), ×10 (emodialisi).

## piperacillina-tazobactam
Fonte: SmPC "Piperacillin 2g / Tazobactam 250mg" (eMC 8757) § 5.2.
- Legame 30%; t½ piperacillina 0,7-1,2 h; escrezione renale 68% immodificata.
- Pediatria (popPK, 9 mesi-12 anni): CL 5,64 mL/min/kg = 0,338 L/h/kg, "comparable to adults";
  2-9 mesi l'80% di quel valore. V 0,243 L/kg, indipendente dall'età.
- Adulto: CL ricavata da V 0,243 e t½ 0,7-1,2 h => 0,14-0,24 L/h/kg (calcolo dichiarato).
- Anziano: t½ +32%. Cirrosi: +25%. Emodialisi rimuove 30-50% della dose.

## ceftazidima
Fonte: USPI ceftazidime (DailyMed 112c5457, agosto 2026) § Clinical Pharmacology; SmPC eMC 6346 § 5.2.
- Adulto: CL plasmatica ~115 mL/min = 6,9 L/h => 0,099 L/h/kg su 70 kg; CL renale ~100 mL/min.
  t½ 1,9 h (SmPC: ~2 h) => V = CL/ke = 18,9 L = 0,27 L/kg (calcolo dichiarato).
- Legame < 10%. Escrezione renale 80-90% immodificata, per sola filtrazione.
- Anziano oltre 80 anni: t½ 3,5-4 h. Neonato pretermine e a termine: t½ 4,5-7,5 h; dai 2 mesi
  come l'adulto.

## cefepime
Fonte: USPI cefepime (DailyMed de477f37, agosto 2026) § 12.3.
- Adulto: CL totale 120 ± 8 mL/min = 7,2 L/h => 0,103 L/h/kg; Vss 18 ± 2 L = 0,26 L/kg;
  t½ 2 ± 0,3 h; legame 20%; 85% immodificato nelle urine.

## ampicillina e ampicillina-sulbactam
Fonte: USPI UNASYN (DailyMed 155c7ec0, luglio 2026) § Clinical Pharmacology.
- t½ ~1 h in volontari sani; 75-85% immodificato nelle urine in 8 h; legame ampicillina 28%,
  sulbactam 38%.
- CL e V non pubblicati: picco 109-150 mcg/mL dopo 2 g di ampicillina => V ~15,4 L (0,22 L/kg) e
  CL ~10,7 L/h (0,15 L/h/kg), ricavati a un compartimento (calcolo dichiarato).
- Pediatria: "simili all'adulto", t½ ~1 h con 50-75 mg/kg.

## vancomicina
Fonte: USPI vancomycin hydrochloride (DailyMed 7125a7f5, novembre 2026) § Clinical Pharmacology.
- Adulto: CL plasmatica 0,058 L/kg/h, CL renale 0,048 L/kg/h; V 0,3-0,43 L/kg; t½ 4-6 h;
  legame 55%; 75% filtrato immodificato in 24 h. Anefrico: t½ 7,5 giorni.

## linezolid
Fonte: USPI linezolid (DailyMed 870c9600, dicembre 2026) § 12.3, tabella 8.
- Adulto, 600 mg ev q12h: CL 123 ± 40 mL/min = 7,4 L/h => 0,105 L/h/kg (CV 33%);
  t½ 4,8 ± 1,7 h; V allo stato stazionario 40-50 L => 0,57-0,71 L/kg; legame 31%.
- Intervallo della CL su tutti i regimi della tabella: 80-146 mL/min.

## levofloxacina
Fonte: USPI levofloxacin (DailyMed 067e260c, dicembre 2026) § 12.3, tabella 8. Biodisponibilità 0,99,
quindi CL/F vale come CL.
- Adulto: CL 121-182 mL/min secondo regime ed età (500 mg q24h: 175 ± 25 mL/min = 10,5 L/h =>
  0,15 L/h/kg); Vd 83-102 L => 1,2-1,46 L/kg; t½ 6-8,8 h.
- Insufficienza renale: CL 88 (CrCl 50-80), 51 (20-49), 33 mL/min (< 20).

## fluconazolo
Fonte: USPI fluconazole (DailyMed 62bd55be, dicembre 2026) § Pharmacokinetics, tabella 1.
- Adulto: V apparente ~ acqua corporea totale (0,6 L/kg); t½ 30 h (20-50); legame 11-12%.
- CL da AUC0-24 349,9 mg·h/L per 400 mg/die => 1,14 L/h => 0,016 L/h/kg (calcolo dichiarato).

## voriconazolo
Fonte: USPI voriconazole (DailyMed 4cbac6ad, dicembre 2026) § 12.3, tabella 12.
- V allo stato stazionario 4,6 L/kg; legame 58%.
- Cinetica NON LINEARE per saturazione del metabolismo, variabilità interindividuale alta: da 3 a
  4 mg/kg q12h l'AUC sale 2,5 volte. CL ricavata 0,219 L/h/kg a 3 mg/kg e 0,118 a 4 mg/kg, con CV
  53-54%. Un valore atteso di clearance non è definibile: per questo farmaco il controllo sulla
  clearance non si applica, e resta quello sul volume.

## aciclovir
Fonte: USPI acyclovir sodium (DailyMed 23a7cf9e, luglio 2025) § Pharmacokinetics, tabelle 1-3.
- Adulto con CrCl > 80: CL totale 5,1 mL/min/kg = 0,306 L/h/kg; t½ 2,5 h => V 1,10 L/kg (calcolo).
  CrCl 50-80: 3,9 mL/min/kg; 15-50: 3,4; anurico: 0,5. Legame 9-33%; 62-91% renale immodificato.
- Pediatria (3 mesi-16 anni): 10 e 20 mg/kg q8h danno le concentrazioni dei 5 e 10 mg/kg dell'adulto,
  quindi CL/kg circa doppia, ~0,6 L/h/kg.

## ganciclovir / valganciclovir
Fonte: USPI ganciclovir (DailyMed 87afd103, settembre 2026) § 12.3.
- Adulto: CL sistemica 3,52 ± 0,80 mL/min/kg (n = 98) = 0,211 L/h/kg; CL renale 3,20 ± 0,80, cioè
  il 91% della totale; V allo stato stazionario 0,74 ± 0,15 L/kg (n = 98); t½ 3,5 ± 0,9 h;
  legame 1-2%; 91% immodificato nelle urine.
- Insufficienza renale: CL 128 ± 63 mL/min (CrCl 50-79), 57 ± 8 (25-49), 30 ± 13 (< 25).

## teicoplanina
Fonte: SmPC "Teicoplanin 200 mg" (eMC 102415) § 5.2.
- Adulto: Vss 0,7-1,4 L/kg (i valori alti vengono dagli studi con prelievi oltre gli 8 giorni);
  t½ 100-170 h; legame 87,6-90,8%; 80% immodificato nelle urine in 16 giorni.
- CL non pubblicata: da V 1,0 L/kg e t½ 130 h => ~0,0053 L/h/kg (calcolo dichiarato).

## Nota sul tipo di livelli (determina quali controlli sono possibili)
- 14 farmaci di tipo css (beta-lattamici): Cmin in intermittente oppure Css in infusione continua.
- 9 di tipo range (linezolid, azoli, ganciclovir, aciclovir, teicoplanina, colistina): solo Cmin.
- levofloxacina (fq) e vancomicina (auc): due livelli o Css.
- fosfomicina (fauc): Css. Cotrimossazolo (smx): picchi. Aztreonam-avibactam (info): nessun target.
Con due livelli o una Css si ricava la clearance; con una sola valle no. Il confronto fra la
concentrazione misurata e quella attesa dalla dose con CL e V tipici vale invece per tutti.

## posaconazolo
Fonte: USPI posaconazole injection (DailyMed 52d9d29e, dicembre 2026) § 12.3, tabelle 19-20.
- Volontari sani, dose singola ev: CL 6,5 L/h (CV 32%) a 200 mg e 6,9 (CV 27%) a 300 mg
  => ~0,097 L/h/kg; t½ 23,6-24,6 h => V ~232 L, cioè 3,3 L/kg (calcolo dichiarato).
- Nei pazienti l'esposizione è più bassa: AUC0-12 5570 contro 8840 ng·h/mL a 200 mg, quindi una
  clearance circa 1,6 volte quella dei sani. Cmin a 300 mg/die: 1090 ng/mL (CV 44%).

## isavuconazolo
Fonte: USPI CRESEMBA (DailyMed 8f7f73b8, aprile 2025) § 12.3.
- Vss ~450 L => 6,4 L/kg; legame > 99% (albumina); AUC0-∞ ~100 mg·h/L per 200 mg
  => CL 2 L/h = 0,029 L/h/kg (calcolo dichiarato); escrezione 46% feci, 45,5% urine (metaboliti).

## colistimetato
Fonte cercata: SmPC Colobreathe (eMC 15872) § 5.2, che però è la via inalatoria.
- Vss 0,09 L/kg in fibrosi cistica; t½ 3,0 h per il colistimetato e 6,4 h per la colistina libera.
- Il colistimetato è un profarmaco e il livello misurato è la colistina formata: la conversione non
  è pubblicata nella scheda del preparato endovenoso. Senza un valore difendibile, per questo
  farmaco il controllo di plausibilità non si applica, ed è dichiarato.

## cefazolina
Fonte: USPI cefazolin (DailyMed 197d5702, dicembre 2026) § Clinical Pharmacology.
- t½ 1,8 h ev. Infusione costante (250 mg in 1 h, poi 100 mg/h): Css 28 mcg/mL alla terza ora
  => CL 3,57 L/h = 0,051 L/h/kg; con t½ 1,8 h, V 9,3 L = 0,13 L/kg (calcoli dichiarati).
- 60% immodificato nelle urine in 6 h, 70-80% in 24 h.

## oxacillina
Fonte: USPI oxacillin (DailyMed 4972ec74, dicembre 2026) § Clinical Pharmacology.
- t½ 0,5 h (20-30 min); picco 43 mcg/mL dopo 500 mg ev lenta => V ~11,6 L (0,17 L/kg) e
  CL ~16 L/h (0,23 L/h/kg), ricavati a un compartimento (calcoli dichiarati).
- Legame 94,2 ± 2,1%; filtrazione e secrezione tubulare, con quota epatica e biliare.

## ceftazidima-avibactam (dose riferita alla ceftazidima)
Fonte: USPI AVYCAZ (DailyMed d9c2803f, aprile 2025) § 12.3, tabella 14.
- Ceftazidima, 2 g q8h: CL 6,86-6,93 L/h (CV 15%) => 0,098 L/h/kg; Vss 17-18,1 L => 0,25 L/kg;
  t½ 2,76-3,27 h; legame < 10%. Coincide con la ceftazidima da sola.
- Avibactam: CL 11,9-13,1 L/h, Vss 22-23 L, legame 5,7-8,2%.

## ceftolozano-tazobactam (dose riferita al ceftolozano)
Fonte: USPI ZERBAXA (DailyMed 70ac1d90, maggio 2026) § 12.3, tabella 10.
- Ceftolozano: Vss 13,5 L (CV 21%) => 0,19 L/kg, pari al liquido extracellulare; AUC0-8 allo stato
  stazionario 186 mg·h/L con 1 g q8h => CL 5,38 L/h = 0,077 L/h/kg (calcolo dichiarato);
  legame 16-21%. Nei pazienti con polmonite, 2 g q8h: AUC0-8 392 (SD 236).

## cefiderocol
Fonte: USPI FETROJA (DailyMed 75c0c785, febbraio 2026) § 12.3, tabella 6.
- CL 5,18 ± 0,89 L/h => 0,074 L/h/kg; V 18,0 ± 3,36 L => 0,257 L/kg; t½ 2-3 h; legame 40-60%;
  90,6% immodificato nelle urine.
- Pazienti con polmonite, 2 g q8h: AUC0-24 1773 ± 990 mg·h/L; sani 1175 ± 203.

## ceftobiprolo
Fonte: USPI ZEVTERA (DailyMed 2bd685df, ottobre 2026) § 12.3, tabella 11.
- 500 mg di ceftobiprolo q8h: CL 4,98 ± 0,582 L/h => 0,071 L/h/kg; Vss 18 L => 0,257 L/kg;
  t½ 3,3 ± 0,3 h; legame 16%; 83% immodificato nelle urine.
- Insufficienza renale: AUC ×2,5 (CrCl 30-50), ×3,3 (< 30).

## meropenem-vaborbactam (dose riferita al meropenem)
Fonte: USPI VABOMERE (DailyMed e237fd0f, febbraio 2026) § 12.3, tabella 4.
- Meropenem, 2 g q8h in 3 h: CL 14,6-15,1 L/h (SD 2,7-2,8) => 0,21 L/h/kg; t½ 1,22-1,50 h
  => V ~26 L, cioè 0,38 L/kg (calcolo dichiarato).
- Vaborbactam: CL 10,9-12,3 L/h, t½ 1,68-1,99 h.

## ceftarolina
Fonte: USPI Teflaro (DailyMed 3ecde48b, novembre 2024) § 12.3, tabella 8 e § Distribution.
- 600 mg q12h: CL 9,58-9,60 L/h (SD 1,4-1,85) => 0,137 L/h/kg; Vss mediano 20,3 L (18,3-21,6)
  => 0,29 L/kg, pari al liquido extracellulare; t½ 1,60 h dose singola, 2,66 h a dosi ripetute;
  legame ~20%.

## aztreonam-avibactam (dose riferita all'aztreonam)
Fonte: USPI EMBLAVEO (DailyMed be1a6c99, giugno 2026) § 12.3, tabella 6.
- Aztreonam: CL 10,2 L/h (CV 22%) => 0,146 L/h/kg; Vss 21,4 L (CV 23%) => 0,306 L/kg;
  t½ 2,03 ± 0,69 h; legame 38%; 64-76% immodificato nelle urine.
- Avibactam: CL 18 L/h (CV 39%), Vss 37,8 L (CV 73%).

## fosfomicina
Fonte: SmPC Fomicyt 40 mg/ml (eMC 100356) § 5.2.
- V apparente ~0,30 L/kg; legame trascurabile; 80-90% renale in 12 h.
- t½ ~2 h nei giovani sani, 3,6-3,8 h negli anziani e nei critici => CL 0,104 L/h/kg nei sani e
  0,055 nei critici (calcoli dichiarati).
- Pediatria 3-15 anni e neonati a termine: "generalmente simili all'adulto".

## cotrimossazolo (dose riferita al trimetoprim)
Fonte: USPI sulfamethoxazole-trimethoprim (DailyMed ede74118, ottobre 2022) § Clinical Pharmacology.
- Trimetoprim: t½ 8-10 h; legame 44%; Css media 1,72 mcg/mL con 160 mg bid
  => CL 7,75 L/h = 0,11 L/h/kg e V ~100 L = 1,43 L/kg (calcoli dichiarati).
- Sulfametossazolo: t½ 10 h; legame 70%; Css totale 68 e libera 57,4 mcg/mL con 800 mg bid
  => CL 0,98 L/h = 0,014 L/h/kg e V ~14 L = 0,20 L/kg.

## Farmaci senza dato pediatrico nella scheda
Meropenem, piperacillina, aciclovir e ampicillina-sulbactam pubblicano la clearance pediatrica. Per
gli altri si scala quella dell'adulto con l'allometria (esponente 0,75 sulla clearance, 1 sul
volume), assunzione dichiarata nel referto.

# Tetto di dose

Né la stima bayesiana né il referto di consulenza propongono una dose più alta della dose massima
delle schede PIGATO per quel farmaco e quell'età. Oltre quel valore la decisione resta al clinico e
non esce da un calcolo (scelta di Marcello, 29/12/2026). Il referto dichiara sempre il tetto e la
sua fonte; quando il tetto limita la proposta, scrive anche quale dose servirebbe per il target.

Il tetto non vincola: nel referto di consulenza chi compila può scrivere una dose più alta, e in
quel caso il referto riporta la dose scelta, il tetto e che la decisione è di chi compila.

I valori stanno in `TETTI` e `TETTI_FIBROSI` in `pigato_bayes/models.py`.

| Farmaco | Età | Tetto | Fonte |
| --- | --- | --- | --- |
| Daptomicina | < 2 mesi | 12 mg/kg/die | 6 mg/kg ogni 12 h, UpToDate/Lexidrug |
| | 2 mesi – 1 anno | 14 mg/kg/die | estremo alto dell'intervallo 6–14 mg/kg, UpToDate/Lexidrug |
| | 1 – 11 anni | 12 mg/kg/die | 12 mg/kg nella batteriemia da S. aureus sotto i 7 anni (FDA, SmPC); 10–12 da modelli PK a 7–11 anni (UpToDate/Lexidrug) |
| | 12 – 17 anni | 12 mg/kg/die | scelta di Marcello: stessa dose dell'adulto contro l'enterococco (vedi sotto) |
| | adulto | 12 mg/kg/die | 10 mg/kg nella batteriemia da MRSA, fino a 12 nelle infezioni gravi (UpToDate/Lexidrug) |
| Ciprofloxacina | < 18 anni | 10 mg/kg/dose, 30 mg/kg/die, max 400 mg/dose e 1,2 g/die | Red Book 2024-2027, Tabella 4.3 |
| | adulto | 400 mg/dose, 1,2 g/die | Farmacotherapeutisch Kompas; IDSA AMR 2026 |
| Gentamicina | < 18 anni | 7,5 mg/kg/dose | Red Book 2024-2027, Tabella 4.3 |
| | adulto | 7 mg/kg/dose | Farmacotherapeutisch Kompas |
| Tobramicina | < 2 anni | 9,5 mg/kg/dose | UpToDate/Lexidrug |
| | 2 – 7 anni | 8,5 mg/kg/dose | UpToDate/Lexidrug |
| | 8 – 17 anni | 7 mg/kg/dose | UpToDate/Lexidrug |
| | adulto | 6 mg/kg/dose | Farmacotherapeutisch Kompas |
| | fibrosi cistica, < 18 anni | 10 mg/kg/dose, max 600 mg | scelta del servizio |
| Amikacina | < 18 anni | 30 mg/kg/dose, max 1,5 g/die | schede PIGATO (Viscoli 1991, EORTC 1993); Kinderformularium |
| | adulto | 15 mg/kg/dose, max 1,5 g/die | Farmacotherapeutisch Kompas |
| | fibrosi cistica, < 18 anni | 40 mg/kg/dose | schede PIGATO |
| Ceftriaxone | neonato (< 28 giorni) | 50 mg/kg/die | schede PIGATO |
| | 28 giorni – 17 anni | 100 mg/kg/die, max 4 g/die | schede PIGATO: 100 mg/kg ogni 24 h, fino a 4 g/die in meningite ed endocardite |
| | adulto | 4 g/die | schede PIGATO: 2 g ogni 24 h, 2–4 g/die in meningite ed endocardite |
| Dalbavancina | < 6 anni | 22,5 mg/kg, max 1500 mg | Red Book 2024-2027, Tabella 4.3 |
| | 6 – 17 anni | 18 mg/kg, max 1500 mg | Red Book 2024-2027, Tabella 4.3 |
| | adulto | 1500 mg | SmPC Xydalba; Farmacotherapeutisch Kompas |

## Come si applica

- I limiti per 24 ore si riportano all'intervallo in uso. A intervalli più lunghi di 24 ore vale il
  limite per dose, perché negli schemi a intervallo esteso la dose per somministrazione non cambia.
- Gli aminoglicosidi si somministrano ogni 24 ore (scelta del servizio): il tetto si legge a
  quell'intervallo, e gli intervalli più lunghi della tabella servono quando la valle non scende in
  tempo.
- Per la tobramicina, scegliere il modello di Hennig 2008 vale come dichiarare la fibrosi cistica,
  perché quel modello è costruito su quei pazienti.
- Una dose già somministrata sopra il tetto non viene abbassata dal tetto: le riduzioni le decidono i
  target e le soglie di tossicità.
- Per la dalbavancina il tetto limita la dose della simulazione nel forecast.

## Daptomicina dai 12 anni

Il tetto è 12 mg/kg/die, come nell'adulto, e non i 7 mg/kg della scheda tecnica (SmPC Cubicin e
USPI FDA, 12-17 anni) né gli 8-10 mg/kg che UpToDate/Lexidrug ricava da modelli PK. La
giustificazione viene dall'adulto e da una simulazione, non da esposizioni pediatriche misurate:
nell'adulto l'alta dose contro l'enterococco resistente alla vancomicina (≥ 10 mg/kg) è associata a
sopravvivenza e clearance microbiologica migliori (Britt NS, et al. Clin Infect Dis
2017;64:605-613, 911 pazienti, retrospettivo), e la simulazione di Olney KB, et al. J Clin
Pharmacol 2024;64:860-865 chiede 10-14 mg/kg a quell'età per l'AUC24/MIC 666. Olney KB, et al.
Pediatr Infect Dis J 2025;44:962-964 riporta 4 bambini trattati con 17-20 mg/kg al giorno, con
AUC24 mediana 378 mg·h/L; letta solo nell'abstract. Il referto dichiara la provenienza del valore.

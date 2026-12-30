# Tetto di dose

Né la stima bayesiana né il referto di consulenza propongono una dose più alta della dose massima
delle schede PIGATO per quel farmaco e quell'età. Tutti e 35 i farmaci del referto hanno un tetto
nell'adulto; l'unica lacuna pediatrica è l'aztreonam-avibactam, per cui le schede non danno una dose
sotto i 18 anni. Oltre quel valore la decisione resta al clinico e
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

## Farmaci del referto di consulenza

Il tetto è la dose più alta che la scheda PIGATO dà per quell'età, indicazioni comprese (meningite,
endocardite, osteomielite, Pneumocystis, Gram-negativi resistenti), secondo la regola della dose più
alta. I valori sono per 24 ore dove la scheda ragiona per dose giornaliera.

| Farmaco | Neonato | Bambino | Adulto |
| --- | --- | --- | --- |
| Vancomicina | 60 mg/kg/die | 80 mg/kg/die; dai 12 anni 70 con max 3,6 g/die | 45 mg/kg/die |
| Meropenem | 120 mg/kg/die | 120 mg/kg/die, max 2 g/dose e 6 g/die | 6 g/die |
| Meropenem-vaborbactam | — | meropenem 120 mg/kg/die, max 2 g/dose | meropenem 6 g/die |
| Piperacillina-tazobactam | piperacillina 480 mg/kg/die | piperacillina 400 mg/kg/die, max 4 g/dose e 16 g/die | piperacillina 16 g/die |
| Ceftazidima | 150 mg/kg/die | 300 mg/kg/die, max 12 g/die | 9 g/die |
| Ceftazidima-avibactam | ceftazidima 90 mg/kg/die | ceftazidima 150 mg/kg/die, max 2 g/dose | ceftazidima 6 g/die |
| Cefepime | 120 mg/kg/die | 150 mg/kg/die, max 6 g/die | 6 g/die |
| Cefiderocol | 120 mg/kg/die | 180 mg/kg/die, max 2 g/dose | 8 g/die |
| Cefazolina | 150 mg/kg/die | 150 mg/kg/die, max 12 g/die | 6 g/die |
| Ceftarolina | 18 mg/kg/die | 45 mg/kg/die, max 600 mg/dose e 1,8 g/die | 1,8 g/die |
| Ceftobiprolo | 30 mg/kg/die | 45 mg/kg/die, max 500 mg/dose | 2 g/die |
| Ceftolozano-tazobactam | ceftolozano 60 mg/kg/die | ceftolozano 150 mg/kg/die, max 2 g/dose | ceftolozano 6 g/die |
| Ampicillina | 400 mg/kg/die | 400 mg/kg/die, max 12 g/die | 12 g/die |
| Ampicillina-sulbactam | ampicillina 300 mg/kg/die | ampicillina 400 mg/kg/die, max 2 g/dose e 12 g/die | ampicillina 18 g/die |
| Oxacillina | 300 mg/kg/die | 200 mg/kg/die, max 12 g/die | 12 g/die |
| Aztreonam-avibactam | — | nessuna dose nelle schede | aztreonam 6 g/die |
| Linezolid | 36 mg/kg/die, max 600 mg/die | 30 mg/kg/die, max 1200 mg/die | 1200 mg/die |
| Levofloxacina | 30 mg/kg/die | 20 mg/kg/die, max 500 mg/dose e 1 g/die | 1 g/die |
| Teicoplanina | 16 mg/kg/die | 24 mg/kg/die | 24 mg/kg/die |
| Fosfomicina | 200 mg/kg/die | 400 mg/kg/die, max 8 g/dose e 24 g/die | 24 g/die |
| Colistimetato | 0,075 MUI/kg/die | 0,21 MUI/kg/die, max 12 MUI/die | 12 MUI/die |
| Cotrimossazolo | trimetoprim 12 mg/kg/die | trimetoprim 20 mg/kg/die | trimetoprim 20 mg/kg/die |
| Fluconazolo | 25 mg/kg/die | 25 mg/kg/die, max 1600 mg/die | 800 mg/die |
| Voriconazolo | — | 18 mg/kg/die | 12 mg/kg/die, max 800 mg/die |
| Posaconazolo | — | 24 mg/kg/die, max 800 mg/die | 800 mg/die |
| Isavuconazolo | — | 24 mg/kg/die, max 600 mg/die | 600 mg/die |
| Ganciclovir-valganciclovir | 32 mg/kg/die | 32 mg/kg/die, max 1800 mg/die | 1800 mg/die |
| Aciclovir | 60 mg/kg/die | 60 mg/kg/die fino a 12 anni, poi 30 | 30 mg/kg/die |

Scelte dichiarate in questa tabella, approvate da Marcello il 30/12/2026:

- Nelle associazioni il tetto è riferito a un solo componente, lo stesso delle schede e del livello
  dosato: piperacillina, ampicillina, ceftazidima, meropenem, ceftolozano, aztreonam, trimetoprim. Il
  referto lo scrive accanto al campo della dose.
- Ganciclovir e valganciclovir sono una voce sola: il tetto prende la dose più alta delle due vie, cioè
  il valganciclovir per bocca (16 mg/kg ogni 12 h), perché il referto non chiede la via.
- Aciclovir sotto i 12 anni: 60 mg/kg/die sono i 20 mg/kg ogni 8 h dell'infezione neonatale da herpes
  simplex e, nel bambino più grande, l'equivalente dei 500 mg/m² ogni 8 h della varicella
  dell'immunocompromesso.
- Fluconazolo: i 1600 mg/die dei 12-18 anni vengono dai casi eccezionali della scheda, mentre
  nell'adulto la scheda si ferma a 800 mg/die.
- Il tetto della fibrosi cistica alza anche la piperacillina (600 mg/kg/die, massimo 24 g). Per
  ceftazidima, meropenem e cotrimossazolo la dose della fibrosi cistica è più bassa di quella
  ordinaria e non cambia nulla.
- Linezolid nell'adulto (1200 mg/die) e voriconazolo nel bambino (18 mg/kg/die) sono i due casi in cui
  il target chiede più del tetto: la proposta resta, con l'avviso.

## Azoli: l'aumento guidato dal TDM esce dalla scheda tecnica

Per i quattro azoli il TDM chiede regolarmente una dose più alta di quella della scheda tecnica, e
l'avviso lo dice. Gatti M, et al. Crit Care 2022;26:178 (tabella 1) non pubblica dosi massime: dà solo
l'aumento guidato dalla valle, e per due farmaci lo ottiene accorciando l'intervallo.

| Farmaco | Aumento della fonte | Effetto sulla dose giornaliera |
| --- | --- | --- |
| Fluconazolo | +25% con valle sotto 10 mg/L | +25% |
| Voriconazolo | ogni 6–8 h con valle sotto 1 mg/L (da ogni 12 h) | fino al doppio |
| Posaconazolo | ogni 12 h con valle sotto 1 mg/L (da ogni 24 h) | il doppio |
| Isavuconazolo | +25–50% con valle sotto 1 mg/L | +25–50% |

Le stesse regole, con qualche differenza nei valori di riduzione, sono nella serie pediatrica dello
stesso gruppo (Gatti M, et al. Front Pharmacol 2021;12:755075), che non riporta dosi in mg/kg.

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

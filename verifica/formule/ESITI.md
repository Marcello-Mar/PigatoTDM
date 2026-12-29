# PIGATO TDM: controllo delle formule renali, di taglia corporea e dell'AUC (28/12/2026)

Thread B del controllo finale. Repository Marcello-Mar/PigatoTDM, ramo `verifica-formule-renali`
([PR 16](https://github.com/Marcello-Mar/PigatoTDM/pull/16), in bozza), base `main` dopo la PR 15.
Ricalcolo indipendente in R: `verifica/formule/` (1094 casi, 12 formule), scritto dalle
pubblicazioni senza usare codice PIGATO; esito completo in `verifica/formule/esito.txt`.

## Esiti

| Formula | Fonte | Esito | Scarto del ricalcolo in R |
| --- | --- | --- | --- |
| Schwartz bedside, k 0,413 | Schwartz 2009, JASN 20:629-637 (PMC2653687) | corretta | 3e-14% |
| CKiD U25 creatinina | Pierce 2021, Kidney Int 99:948-956, Tab. 2 (PMC9083470) | corretta | 0,055% (K arrotondati nel paper) |
| CKiD U25 cistatina C | Pierce 2021, Tab. 2 | corretta | 0,12% (idem) |
| CKD-EPI 2021 | Inker 2021, NEJM 385:1737-1749, Tab. 2 (PMC8822996) | corretta | 0 |
| CKD-EPI cistatina 2012 | Inker 2012, NEJM 367:20-29, Tab. 2 (PMC4398023) | corretta | 0 |
| Schwartz neonatale, k 0,31 | Smeets 2022, JASN 33:1277-1292 (PMC9257816) | corretta; citazione era assente | 0 |
| **Pretermine peso/creatinina** | Wilhelm-Bals 2019, Pediatr Nephrol (PDF) | **sbagliata: mancavano i due esponenti** | 7e-14% dopo la correzione |
| Cockcroft-Gault | Cockcroft 1976, Nephron 16:31-41 (solo abstract) | corretta | 0 |
| BSA di Mosteller | Mosteller 1987, NEJM 317:1098 (solo abstract) | corretta | 2e-14% |
| FFM Al-Sallami / Janmahasatian | Al-Sallami 2015, eq. 6a-6b; Janmahasatian 2005, eq. 20-21 (PDF) | corretta | 3e-14% |
| Creatinina attesa per età | Ceriotti 2008 (PDF) fino a 15 anni; Johansson 2011 (PDF) oltre | corretta | 0,0012% (raccordo 15-18 anni) |
| AUC da due livelli | Sawchuk-Zaske 1976 (solo abstract) | corretta, con un limite | 7e-14% |

### Numeri pubblicati riprodotti

| Fonte | Numeri | Scarto |
| --- | --- | --- |
| Pierce 2021, Tab. 2 | 10 valori di K | ≤ 0,08 (arrotondamento del paper) |
| Ceriotti 2008, Tab. 3 | 8 medie di creatinina per fascia d'età (22,9 a 53,1 µmol/L) | ≤ 0,05 µmol/L |
| Wilhelm-Bals, Tab. 1 | eGFR sulle mediane dei pretermine: 18,7 contro inulina 18,8 | 0,5% |
| Rhodin 2009 | GFR a 1 anno pari al 90% dell'adulto: 90,4% con la serie teorica | 0,4 punti |
| Janmahasatian e Al-Sallami | 4 valori di controllo calcolati dal thread dei modelli PK | 0 |

Riprodotti i 10 valori di K stampati in Pierce 2021 (35,7 / 36,0 / 50,8 maschi; 33,1 / 33,3 / 41,4
femmine; 74,8 / 77,1 maschi cistatina; 76,5 / 68,3 femmine cistatina): scarto massimo 0,08, cioè
l'arrotondamento del paper. È l'unico dei lavori letti che pubblica numeri ricalcolabili.

## Errore corretto

**eGFR del pretermine.** La formula è 2,32 × peso(g)^0,64 / creatinina(µmol/L)^0,62; l'app
calcolava 2,32 × peso / creatinina. A 1200 g con creatinina 0,8 mg/dL dava 39 invece di 15,5
mL/min/1,73 m², cioè 2,5 volte il valore giusto; l'inulina misurata nei pretermine dello studio ha
mediana 18,8 (IQR 15,3-25,0). Effetto sui prior: clearance di partenza della ciprofloxacina
(Hirt) da -27% a -47% nei pretermine provati; daptomicina invariata nei primi mesi e da -5% a
-22% nell'ex pretermine con creatinina alta (misurato insieme alla PR 17). Nessun caso di
riferimento mapbayr cambia.

## Altre correzioni della PR 16

- Avviso di estrapolazione oltre i 28 giorni di vita per la formula neonatale (Smeets: nati a
  termine, 0-28 giorni) e per quella del pretermine (mediana 3 giorni di vita).
- Referto sotto i 2 anni: niente fasce dell'adulto, che chiamavano "gravemente ridotta" la
  funzione renale fisiologica di un neonato.
- Formula di ripiego: quando manca l'altezza la nota dice quale formula è stata usata davvero.
- AUC da due livelli: non si calcola più se il picco cade durante l'infusione (prima dava un Cmax
  retroestrapolato oltre la fine dell'infusione, quindi più alto del vero).
- Citazioni corrette o completate: Smeets, Wilhelm-Bals, Johansson 2011, Junge 2004.

## Valori assunti, da dichiarare

1. **Creatinina attesa per età, fra 17 e 18 anni**: Johansson 2011 dà l'equazione di Ceriotti
   fino a 15 anni e due raccordi lineari fra 15 e 17, poi 84 e 69,5 µmol/L dai 18. Fra 17 e 18
   non c'è equazione: le rette vengono prolungate, e a 18 anni valgono esattamente 84 e 69,5.
   I due valori adulti sono i punti centrali degli intervalli di Ceriotti (uomini 64-104, donne
   49-90), anche se Johansson li cita da Junge 2004, i cui intervalli sono diversi. Resta aperta
   la correzione a Ceriotti (Clin Chem 2008;54(7):1261), non ancora reperita: non si sa che cosa
   modifichi.
2. **FFM sotto i 3 anni**: Al-Sallami è costruito su dati da 3 a 29 anni, e nel neonato il
   fattore maturativo è già al suo asintoto (0,88 nel maschio, 1,11 nella femmina), cioè il
   modello adulto riscalato. La gentamicina si usa soprattutto lì.
3. **Schwartz neonatale fra 1 mese e 1 anno**: k 0,31 è ricavata in nati a termine di 0-28 giorni
   (accuratezza entro il 30% nel 74,4% dei casi, su 43 neonati critici), non in lattanti.
4. **Formula del pretermine oltre i primi giorni di vita**: sviluppata a mediana 3 giorni, 41 dei
   44 neonati sotto le 32 settimane.
5. **Cockcroft-Gault, Mosteller, Sawchuk-Zaske**: i tre PDF non sono nella raccolta. Le formule
   sono quelle riportate da fonti terze (Nicolau, Antibiotics 2020, Tab. 1; Pottel, Pediatr
   Nephrol 2017; Chen, Pharmacol Res Perspect 2021), coerenti con gli abstract.
6. **Creatinina equivalente**: quando la massa muscolare è ridotta, ai modelli PK si passa la
   creatinina che darebbe lo stesso eGFR della cistatina. Nessuna pubblicazione valida questo
   passaggio; è una scelta dell'app, già dichiarata nel referto.
7. **Clearance assoluta** = eGFR × BSA/1,73: identità algebrica, non una formula pubblicata.

## Limiti misurati

- **AUC da due livelli**: la fase di infusione è un trapezio lineare, quindi l'AUC sottostima
  quella esatta (dose/CL) fino all'8,5% con infusioni fino a 2 h e fino al 14,3% con 3 h. Con
  valle bassa e infusione breve l'errore resta sotto il 2%. Non l'ho cambiata perché è il metodo
  di Sawchuk-Zaske come lo si usa in clinica; se si vuole, la forma esatta è
  dose/(CL·τ)·24 con CL ricavata dai due livelli.
- **Arrotondamento della dose giornaliera**: corretto il 29/12/2026 su scelta di Marcello. Fra
  1000 e 2000 mg/die il passo era di 250 mg e una variazione del 25% veniva applicata fra il 14%
  e il 33% (900 mg +25% diventava 1000, cioè +11%; 1500 mg -25% diventava 1000, cioè -33%). Con
  il passo di 100 mg lo scarto resta entro il 5%. Un test percorre tutte le dosi da 200 a 20000
  mg con variazioni di ±25% e ±50% e verifica che lo scarto non superi il 6%.

## Segnalazioni al thread dei modelli PK (non corrette qui)

- `egfr_atteso_eta` usava 112 / 55,4 / 3,33 attribuite a Rhodin 2009, che con l'esponente 3/4 dà
  121,2 mL/min per 70 kg, 47,7 settimane e Hill 3,40; la terna in uso non riproduceva il 90% a un
  anno scritto nell'articolo e confrontava una scala per 70 kg con un eGFR indicizzato. Corretta
  dalla PR 17.
- `_llanos_paez` usa la stessa terna: confermata sulla Tabella 2 del PDF, dove però l'esponente
  è 0,75 sulla massa magra mentre la serie empirica di Rhodin è stimata con 0,632. È una scelta
  degli autori, riprodotta fedelmente dall'app.
- In dialisi la PR 17 non applica più nessuna correzione quando manca l'altezza: la clearance di
  partenza della daptomicina risulta tre volte più alta. Segnalato.

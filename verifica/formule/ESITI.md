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
| **Pretermine peso/creatinina** | Wilhelm-Bals 2019, Pediatr Nephrol (doi 10.1007/s00467-019-04257-z) | **sbagliata: mancavano i due esponenti** | 7e-14% dopo la correzione |
| Cockcroft-Gault | Cockcroft 1976, Nephron 16:31-41 (solo abstract) | corretta | 0 |
| BSA di Mosteller | Mosteller 1987, NEJM 317:1098 (solo abstract) | corretta | 2e-14% |
| FFM Al-Sallami / Janmahasatian | Al-Sallami 2015; Janmahasatian 2005 (solo abstract) | coincide con clinPK | 3e-14% |
| Creatinina attesa per età | Ceriotti 2008 via clinPK | coincide con clinPK | 0,0012% (interpolazione 15-18 anni) |
| AUC da due livelli | Sawchuk-Zaske 1976 (solo abstract) | corretta, con un limite | 7e-14% |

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

1. **Creatinina attesa per età**: la forma analitica (−2,37330 − 12,91367·ln(età) +
   23,93581·√età per ≤ 15 anni; rette 9,5471·età − 87,847 e 4,7137·età − 15,347 fra 15 e 18
   anni; 84 e 69,5 µmol/L nell'adulto) viene da `clinPK::calc_creat`, fonte secondaria. Ceriotti
   2008 pubblica intervalli di riferimento, non una funzione continua; Junge 2004 dà 0,73-1,18
   mg/dL nell'uomo e 0,55-1,02 nella donna, intervalli, non le medie 84 e 69,5. Né Ceriotti né
   Johansson 2011 sono nella raccolta. Ceriotti ha una correzione (Clin Chem 2008;54(7):1261) non
   ancora letta. La funzione entra nella clearance di Llanos-Paez (gentamicina, amikacina e
   tobramicina per analogia) come (creatinina attesa/misurata)^0,55.
2. **FFM**: Al-Sallami e Janmahasatian non sono nella raccolta e i loro abstract non danno
   coefficienti. L'abstract del congresso PAGE conferma la forma (sigmoide sull'età postnatale con
   asintoto al modello adulto); i coefficienti coincidono con `clinPK::calc_ffm`, fonte
   secondaria. Al-Sallami è costruito su dati da 3 a 29 anni: sotto i 3 anni è estrapolazione, e
   la gentamicina si usa soprattutto lì.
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

## Limiti misurati, non corretti

- **AUC da due livelli**: la fase di infusione è un trapezio lineare, quindi l'AUC sottostima
  quella esatta (dose/CL) fino all'8,5% con infusioni fino a 2 h e fino al 14,3% con 3 h. Con
  valle bassa e infusione breve l'errore resta sotto il 2%. Non l'ho cambiata perché è il metodo
  di Sawchuk-Zaske come lo si usa in clinica; se si vuole, la forma esatta è
  dose/(CL·τ)·24 con CL ricavata dai due livelli.
- **Arrotondamento della dose giornaliera**: fra 1000 e 2000 mg/die il passo di 250 mg porta a
  uno scarto fino all'11% dalla variazione proposta (900 mg +25% diventa 1000, cioè +11%; 1500
  mg -25% diventa 1000, cioè -33%). Nelle altre fasce lo scarto non supera il 6%. In attesa di
  decisione da Marcello.

## Segnalazioni al thread dei modelli PK (non corrette qui)

- `egfr_atteso_eta` usava 112 / 55,4 / 3,33 attribuite a Rhodin 2009, che con l'esponente 3/4 dà
  121,2 mL/min per 70 kg, 47,7 settimane e Hill 3,40; la terna in uso non riproduceva il 90% a un
  anno scritto nell'articolo e confrontava una scala per 70 kg con un eGFR indicizzato. Corretta
  dalla PR 17.
- `_llanos_paez` usa la stessa terna, ma lì fa parte del modello pubblicato della gentamicina:
  resta in attesa del PDF.
- In dialisi la PR 17 non applica più nessuna correzione quando manca l'altezza: la clearance di
  partenza della daptomicina risulta tre volte più alta. Segnalato.

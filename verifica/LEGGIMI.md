# Verifica PIGATO TDM contro mrgsolve/mapbayr (24/11/2026)
PIGATO: Marcello-Mar/PigatoTDM, branch verifica-mapbayr (PR #9, base bcad55f); numpy 2.5.3, scipy 1.18.1
Riferimento: R 4.3.3; mrgsolve 2.0.1 e mapbayr 0.10.2 da CRAN (tarball SHA-256 e07ca06a…8ebd e 63e64f7d…f978).
  Prima prova con le versioni di sviluppo GitHub (mrgsolve 2.1.0.9000, mapbayr 0.10.2.9002): stessi risultati.
  I modelli dichiarano ETA1…ETAn in $PARAM, come richiede mapbayr 0.10.x.
Omega: quelli pubblicati, senza la riduzione di Q e V2 (tolta dall'app il 24/11/2026).

comune/prior_indipendenti.R  prior, omega, sigma ricalcolati dalle formule delle fonti (senza codice PIGATO)
comune/mapbayr_2cmt.R        MAP a 2 compartimenti (ODE), errore log-additivo o combinato
comune/confronto.py          tabella degli scarti PIGATO vs mapbayr

Daptomicina (cartella dapto/):
  python casi_dapto.py <repo> .   ;  Rscript mapbayr_dapto.R casi_dapto.json mapbayr_dapto.csv
  python confronto_dapto.py       ;  Rscript ../comune/prior_indipendenti.R casi_dapto.json prior_dapto.csv
  python controlli_dapto.py <repo>
Ciprofloxacina (cartella cipro/):
  python casi_cipro.py <repo> .   ;  Rscript ../comune/mapbayr_2cmt.R casi_cipro.json mapbayr_cipro.csv
  python ../comune/confronto.py casi_cipro.json mapbayr_cipro.csv confronto_cipro.csv
  Rscript ../comune/prior_indipendenti.R casi_cipro.json prior_cipro.csv
  python controlli_cipro.py <repo> casi_cipro.json
Dalbavancina e aminoglicosidi (cartella dalba_amino/):
  python casi_dalba_amino.py <repo> .
  Rscript ../comune/mapbayr_2cmt.R casi_dalba.json mapbayr_dalba.csv   (idem per casi_amino.json)
  python ../comune/confronto.py casi_dalba.json mapbayr_dalba.csv confronto_dalba.csv
  Rscript ../comune/prior_indipendenti.R casi_dalba.json prior_dalba.csv

Dalbavancina, modello Mariani finale a 3 compartimenti (aggiunto il 28/12/2026; R 4.5.3, mrgsolve 2.0.1,
mapbayr 0.10.2):
  python casi_dalba3.py <repo> .
  Rscript ../comune/mapbayr_3cmt.R casi_dalba3.json mapbayr_dalba3.csv
  python ../comune/confronto.py casi_dalba3.json mapbayr_dalba3.csv confronto_dalba3.csv
  Rscript ../comune/prior_indipendenti.R casi_dalba3.json prior_dalba3.csv
  Esito: CL e V1 ≤ 0,0003%, AUC24 ≤ 0,22% (trapezi), Cmin ≤ 0,0001%, tempo sotto soglia ≤ 0,0003 h;
  prior, omega e sigma ricalcolati in R identici.
  I casi B* con il modello Mariani restano calcolati con il v1 a 2 compartimenti (DALBA_MODELLI_RITIRATI).

Daptomicina, revisione dell'errore residuo (28/12/2026, R 4.5.3, mrgsolve 2.0.1, mapbayr 0.10.2):
  Soraluce 2018, SD su scala log da 0,123 (varianza del paper) a 0,351; Lim 2021, errore
  proporzionale su scala lineare (mapbayr_dapto.R ha ora anche il modello DV = CP*(1+EPS(1))).
  Esito su 29 casi: CL e V ≤ 0,0001%, AUC24 ≤ 0,013%, Cmin ≤ 0,0002%; prior, omega e sigma
  ricalcolati in R identici su tutti i casi (prima D07 cadeva nel ramo della ciprofloxacina:
  il filtro dei modelli della daptomicina non riconosceva Cohen-Wolkowiez).

Riferimento per i test di regressione:
  python comune/crea_riferimento.py <repo> <repo>/tests/dati/riferimento_mapbayr.json
  (dalla cartella verifica/, dopo aver rigenerato i casi e i CSV di mapbayr)
  I test sono in tests/test_verifica_mapbayr.py.

Requisiti R: install.packages(c("mrgsolve", "mapbayr", "jsonlite")); serve un compilatore C++ (Rtools su Windows).

Riferimento renale della daptomicina ed eGFR di Hirt (28/12/2026, seconda revisione):
  egfr_atteso_eta usa ora i parametri del modello finale di Rhodin 2009 con esponente 3/4
  (121,2 mL/min per 70 kg, TM50 47,7 settimane, Hill 3,40) e li indicizza per 1,73 m²;
  senza altezza la correzione renale non viene applicata. Il ramo Hirt della ciprofloxacina
  ricalcola l'eGFR con la formula di Schwartz del 1976 (k 0,55), che è quella citata
  dall'articolo. Casi rigenerati: dapto 29 (CL e V ≤ 0,0001%, AUC24 ≤ 0,0131%) e cipro 21
  (CL ≤ 0,0004%, V1 ≤ 0,0007%, AUC24 ≤ 0,0261%, Cmin ≤ 0,0758%); prior, omega e sigma
  ricalcolati in R identici in tutti i casi.

Serie di Rhodin e creatinina bassa nella gentamicina (28/12/2026, dai PDF di Rhodin 2009 e
Llanos-Paez 2017): egfr_atteso_eta usa la serie empirica della Tabella 2 di Rhodin (112 mL/min,
TM50 55,4 settimane, Hill 3,33, esponente 0,632 sulla massa magra), indicizzata per 1,73 m²;
_llanos_paez sostituisce una creatinina misurata sotto 30 µmol/L con quella attesa per età e
sesso, come fanno gli autori. Casi di daptomicina (29) e aminoglicosidi (16, con il nuovo A16 a
creatinina 0,20 mg/dL) rigenerati: CL e volumi entro 0,0006%, AUC24 entro 0,0386%; prior, omega e
sigma ricalcolati in R identici. Riferimento di regressione: 84 casi.

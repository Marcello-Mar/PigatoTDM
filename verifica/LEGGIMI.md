# Verifica del calcolo di PIGATO TDM contro mrgsolve e mapbayr

Due controlli indipendenti dal codice di PIGATO, su 84 casi:
- **stima bayesiana**: gli stessi casi passano per mapbayr, con i modelli scritti come equazioni
  differenziali e l'AUC per integrazione (PIGATO usa le soluzioni chiuse e i trapezi);
- **valori a priori**: CL, volumi, omega e sigma ricalcolati in R dalle equazioni degli articoli.

Versioni: mrgsolve 2.0.1 e mapbayr 0.10.2 da CRAN (tarball SHA-256 e07ca06a…8ebd e 63e64f7d…f978);
R 4.5.3 per le stime, R 4.6.2 per i valori a priori. Omega come pubblicati. I modelli dichiarano
ETA1…ETAn in $PARAM, come richiede mapbayr 0.10.x.

## Esito

Scarto massimo fra PIGATO e mapbayr:

| Famiglia | Casi | CL e volumi | AUC24 | Cmin |
| --- | --- | --- | --- | --- |
| Daptomicina | 29 | 0,0002% | 0,013% | 0,0002% |
| Ciprofloxacina | 21 | 0,0007% | 0,026% | 0,076% |
| Dalbavancina, 2 compartimenti | 12 | 0,0006% | 0,19% | 0,0002% |
| Dalbavancina, 3 compartimenti | 6 | 0,0010% | 0,23% | 0,0002% |
| Aminoglicosidi | 16 | 0,0006% | 0,039% | 0,0006% |

Lo scarto sull'AUC viene dai trapezi di PIGATO, non dalla stima. Il tempo sotto soglia della
dalbavancina coincide entro 0,004 h. Valori a priori, omega e sigma ricalcolati in R: identici in
tutti gli 84 casi.

I casi B* con il modello Mariani usano la versione a 2 compartimenti, che l'app non propone
(`models.DALBA_MODELLI_RITIRATI`): provano il motore a 2 compartimenti con l'errore su scala log.

## Come si rifà

    comune/prior_indipendenti.R  prior, omega e sigma dalle formule delle fonti
    comune/mapbayr_2cmt.R        MAP a 2 compartimenti (ODE), errore log-additivo, proporzionale o combinato
    comune/mapbayr_3cmt.R        MAP a 3 compartimenti
    comune/confronto.py          tabella degli scarti PIGATO contro mapbayr

Daptomicina (cartella dapto/):

    python casi_dapto.py <repo> .
    Rscript mapbayr_dapto.R casi_dapto.json mapbayr_dapto.csv
    python confronto_dapto.py
    Rscript ../comune/prior_indipendenti.R casi_dapto.json prior_dapto.csv
    python controlli_dapto.py <repo>

Ciprofloxacina (cartella cipro/):

    python casi_cipro.py <repo> .
    Rscript ../comune/mapbayr_2cmt.R casi_cipro.json mapbayr_cipro.csv
    python ../comune/confronto.py casi_cipro.json mapbayr_cipro.csv confronto_cipro.csv
    Rscript ../comune/prior_indipendenti.R casi_cipro.json prior_cipro.csv
    python controlli_cipro.py <repo>

Dalbavancina a 2 compartimenti e aminoglicosidi (cartella dalba_amino/):

    python casi_dalba_amino.py <repo> .
    Rscript ../comune/mapbayr_2cmt.R casi_dalba.json mapbayr_dalba.csv     # idem per casi_amino.json
    python ../comune/confronto.py casi_dalba.json mapbayr_dalba.csv confronto_dalba.csv
    Rscript ../comune/prior_indipendenti.R casi_dalba.json prior_dalba.csv

Dalbavancina a 3 compartimenti (cartella dalba_amino/):

    python casi_dalba3.py <repo> .
    Rscript ../comune/mapbayr_3cmt.R casi_dalba3.json mapbayr_dalba3.csv
    python ../comune/confronto.py casi_dalba3.json mapbayr_dalba3.csv confronto_dalba3.csv
    Rscript ../comune/prior_indipendenti.R casi_dalba3.json prior_dalba3.csv

Riferimento dei test di regressione (tests/test_verifica_mapbayr.py), dalla cartella verifica/ dopo
aver rigenerato i casi e i CSV di mapbayr:

    python comune/crea_riferimento.py <repo> <repo>/tests/dati/riferimento_mapbayr.json

Requisiti R: install.packages(c("mrgsolve", "mapbayr", "jsonlite")); serve un compilatore C++ (Rtools
su Windows).

## Formule renali, FFM, BSA e AUC da due livelli

Ricalcolo in R nella cartella formule/; fonti, esiti e scelte in docs/fonti/formule-renali.md.

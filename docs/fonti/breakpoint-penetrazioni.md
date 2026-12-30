# Breakpoint EUCAST e penetrazioni tissutali di PIGATO TDM: fonti e scelte

Verifica aggiornata al 29/12/2026. Dati in `pigato_bayes/data/breakpoints.json` e
`pigato_bayes/data/penetration.json`.

## Metodo e limiti

I breakpoint sono stati confrontati voce per voce con il foglio xlsx ufficiale EUCAST
*Clinical Breakpoint Tables v16.1*, valido dal 24/06/2026 (www.eucast.org non è raggiungibile
dall'ambiente di sviluppo, il foglio è stato fornito a mano). L'estrazione tiene conto del testo
ricco delle celle, così che i rimandi alle note in apice non vengano letti come cifre.

Per le penetrazioni tissutali il controllo è stato di tre tipi, dichiarato riga per riga nella
tabella: **fonte letta** quando il testo della pubblicazione è stato letto e il rapporto
ricalcolato; **coerenza e pertinenza** quando sono stati verificati solo la coerenza interna
della voce (typ dentro min-max, base del rapporto, presenza dei riferimenti) e l'esistenza e la
pertinenza della citazione; **estrapolazione dichiarata** per le voci che la scheda stessa
marca come estrapolate da classe o da animale. Su 231 voci, la fonte è stata letta per esteso
solo per quelle marcate nella tabella: per le altre il controllo si è fermato a coerenza interna
e pertinenza della citazione, e questo è il limite principale di questa verifica. Le 21 voci di
cefazolina, ceftriaxone e oxacillina nascono invece tutte dalla lettura della fonte: 12 portano un
Kp ricavato dalle concentrazioni pubblicate e ricalcolato in
[verifica/penetrazioni](../../verifica/penetrazioni/controlli_penetrazioni.py), 9 dichiarano
l'assenza del dato dopo aver cercato la fonte.

Tutti i 361 riferimenti citati sono stati risolti su PubMed o Europe PMC: 339 portano un DOI,
20 dei 22 senza DOI sono stati trovati per citazione. I due non trovati sono discussi in fondo.

## Breakpoint EUCAST

### Voci specie-correlate

| Farmaco | Gruppo | Valori nella scheda | Riga EUCAST v16.1 | Esito |
| --- | --- | --- | --- | --- |
| piperacillin-tazobactam | Enterobacterales | S ≤ 8 / R > 8 / ATU 16 | S ≤ 8 / R > 8 / ATU 16 | coincide |
| piperacillin-tazobactam | Pseudomonas aeruginosa | S ≤ — / R > 16 | S ≤ 0.001 / R > 16 | coincide |
| piperacillin-tazobactam | Enterococcus spp. | S ≤ — / R > 16 | E. faecalis: S ≤ 0.001 / R > 16 | coincide |
| piperacillin-tazobactam | Haemophilus influenzae | S ≤ 0,25 / R > 0,25 | S ≤ 0.25 / R > 0.25 | coincide |
| meropenem | Enterobacterales | S ≤ 2 / R > 8 / R meningite > 2 | (indications other than meningitis): S ≤ 2 / R > 8; (meningitis): S ≤ 2 / R > 2 | coincide |
| meropenem | Pseudomonas aeruginosa | S ≤ 2 / R > 8 / R meningite > 2 | (indications other than meningitis), P. aeruginosa: S ≤ 2 / R > 8; (indications other than meningitis), Pseudomonas other than  P. aeruginosa: S ≤ 2 / R > 8; (meningitis), P. aeruginosa: S ≤ 2 / R > 2 | coincide |
| meropenem | Acinetobacter spp. | S ≤ 2 / R > 8 / R meningite > 2 | (indications other than meningitis): S ≤ 2 / R > 8; (meningitis): S ≤ 2 / R > 2 | coincide |
| meropenem | Streptococcus pneumoniae | S ≤ 2 / R > 2 / R meningite > 0,25 | (indications other than meningitis): S ≤ 2 / R > 2; (meningitis): S ≤ 0.25 / R > 0.25 | coincide |
| meropenem | Streptococchi viridanti | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| meropenem | Haemophilus influenzae | S ≤ 2 / R > 2 / R meningite > 0,25 | (indications other than meningitis): S ≤ 2 / R > 2; (meningitis): S ≤ 0.25 / R > 0.25 | coincide |
| ceftazidime | Enterobacterales | S ≤ 1 / R > 4 | S ≤ 1 / R > 4 | coincide |
| ceftazidime | Pseudomonas aeruginosa | S ≤ — / R > 8 | S ≤ 0.001 / R > 8 | coincide |
| cefepime | Enterobacterales | S ≤ 1 / R > 4 | S ≤ 1 / R > 4 | coincide |
| cefepime | Pseudomonas aeruginosa | S ≤ — / R > 8 | S ≤ 0.001 / R > 8 | coincide |
| cefepime | Streptococcus pneumoniae | S ≤ 1 / R > 2 | S ≤ 1 / R > 2 | coincide |
| cefepime | Streptococchi viridanti | S ≤ 0,5 / R > 0,5 | S ≤ 0.5 / R > 0.5 | coincide |
| cefepime | Haemophilus influenzae | S ≤ 0,25 / R > 0,25 | S ≤ 0.25 / R > 0.25 | coincide |
| ampicillin | Enterobacterales | S ≤ 8 / R > 8 | iv: S ≤ 8 / R > 8; oral (uncomplicated UTI only): S ≤ 8 / R > 8 | coincide |
| ampicillin | Enterococcus spp. | S ≤ 4 / R > 4 | iv: S ≤ 4 / R > 4 | coincide |
| ampicillin | Streptococcus pneumoniae | S ≤ 0,5 / R > 1 / R meningite > 0,06 | iv (indications other than endocarditis and meningitis): S ≤ 0.5 / R > 1; iv (endocarditis and meningitis): S ≤ 0.06 / R > 0.06 | coincide |
| ampicillin | Streptococchi viridanti | S ≤ 0,5 / R > 2 | (indications other than endocarditis): S ≤ 0.5 / R > 2; iv (endocarditis): S ≤ 0.5 / R > 0.5 | coincide |
| ampicillin | Haemophilus influenzae | S ≤ 1 / R > 1 | (indications other than meningitis): S ≤ 1 / R > 1; iv (meningitis): S ≤ Note / R > Note | coincide |
| ampicillin-sulbactam | Enterobacterales | S ≤ 8 / R > 8 | iv: S ≤ 8 / R > 8; oral (uncomplicated UTI only): S ≤ 8 / R > 8 | coincide |
| ampicillin-sulbactam | Haemophilus influenzae | S ≤ 1 / R > 1 | S ≤ 1 / R > 1 | coincide |
| ampicillin-sulbactam | Acinetobacter spp. | S ≤ — / R > — | S ≤ IE / R > IE | coincide |
| avibactam-ceftazidime | Enterobacterales | S ≤ 8 / R > 8 | S ≤ 8 / R > 8 | coincide |
| avibactam-ceftazidime | Pseudomonas aeruginosa | S ≤ 8 / R > 8 | P. aeruginosa: S ≤ 8 / R > 8 | coincide |
| meropenem-vaborbactam | Enterobacterales | S ≤ 8 / R > 8 | S ≤ 8 / R > 8 | coincide |
| meropenem-vaborbactam | Pseudomonas aeruginosa | S ≤ 8 / R > 8 | P. aeruginosa: S ≤ 8 / R > 8 | coincide |
| cefiderocol | Enterobacterales | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| cefiderocol | Pseudomonas aeruginosa | S ≤ 2 / R > 2 | P. aeruginosa: S ≤ 2 / R > 2 | coincide |
| ceftobiprole | Enterobacterales | S ≤ 0,25 / R > 0,25 | S ≤ 0.25 / R > 0.25 | coincide |
| ceftobiprole | Staphylococcus aureus | S ≤ 2 / R > 2 / ATU 2 | S. aureus: S ≤ 2 / R > 2 / ATU 2 | coincide, con nota d'uso nella scheda |
| ceftobiprole | Streptococcus pneumoniae | S ≤ 0,5 / R > 0,5 | S ≤ 0.5 / R > 0.5 | coincide |
| ceftaroline | Enterobacterales | S ≤ 0,5 / R > 0,5 | S ≤ 0.5 / R > 0.5 | coincide |
| ceftaroline | Staphylococcus aureus | S ≤ 1 / R > 2 / ATU 1 | (indications other than pneumonia), S. aureus: S ≤ 1 / R > 2 / ATU 1; (pneumonia), S. aureus: S ≤ 1 / R > 1 / ATU 1 | coincide, con nota d'uso nella scheda |
| ceftaroline | Streptococcus pneumoniae | S ≤ 0,25 / R > 0,25 | S ≤ 0.25 / R > 0.25 | coincide |
| ceftaroline | Haemophilus influenzae | S ≤ 0,03 / R > 0,03 | S ≤ 0.03 / R > 0.03 | coincide |
| ceftolozane-tazobactam | Enterobacterales | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| ceftolozane-tazobactam | Pseudomonas aeruginosa | S ≤ 4 / R > 4 | P. aeruginosa: S ≤ 4 / R > 4 | coincide |
| ceftolozane-tazobactam | Haemophilus influenzae | S ≤ 0,5 / R > 0,5 | (pneumonia): S ≤ 0.5 / R > 0.5 | coincide |
| avibactam-aztreonam | Enterobacterales | S ≤ 4 / R > 4 | S ≤ 4 / R > 4 | coincide |
| linezolid | Staphylococcus aureus | S ≤ 4 / R > 4 | S ≤ 4 / R > 4 | coincide |
| linezolid | Stafilococchi coagulasi-negativi | S ≤ 4 / R > 4 | S ≤ 4 / R > 4 | coincide |
| linezolid | Enterococcus spp. | S ≤ 4 / R > 4 | S ≤ 4 / R > 4 | coincide |
| linezolid | Streptococchi gruppi A, B, C, G | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| linezolid | Streptococcus pneumoniae | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| levofloxacin | Enterobacterales | S ≤ 0,5 / R > 1 | S ≤ 0.5 / R > 1 | coincide |
| levofloxacin | Pseudomonas aeruginosa | S ≤ — / R > 2 | S ≤ 0.001 / R > 2 | coincide |
| levofloxacin | Acinetobacter spp. | S ≤ 0,5 / R > 1 | S ≤ 0.5 / R > 1 | coincide |
| levofloxacin | Staphylococcus aureus | S ≤ — / R > 1 | S. aureus: S ≤ 0.001 / R > 1; Coagulase-negative staphylococci: S ≤ 0.001 / R > 1 | coincide |
| levofloxacin | Stafilococchi coagulasi-negativi | S ≤ — / R > 1 | S. aureus: S ≤ 0.001 / R > 1; Coagulase-negative staphylococci: S ≤ 0.001 / R > 1 | coincide |
| levofloxacin | Streptococchi gruppi A, B, C, G | S ≤ — / R > 2 | S ≤ 0.001 / R > 2 | coincide |
| levofloxacin | Streptococcus pneumoniae | S ≤ — / R > 2 | S ≤ 0.001 / R > 2 | coincide |
| levofloxacin | Haemophilus influenzae | S ≤ 0,06 / R > 0,06 | S ≤ 0.06 / R > 0.06 | coincide |
| levofloxacin | Enterococcus spp. | S ≤ 4 / R > 4 | riga letta sul foglio | coincide |
| ciprofloxacin | Enterobacterales | S ≤ 0,25 / R > 0,5 / R meningite > 0,125 / ATU 0,5 | Salmonella spp.: S ≤ 0.06 / R > 0.06; (indications other than meningitis): S ≤ 0.25 / R > 0.5 / ATU 0.5; (meningitis): S ≤ 0.125 / R > 0.125 | coincide, con nota d'uso nella scheda |
| ciprofloxacin | Pseudomonas aeruginosa | S ≤ — / R > 0,5 | S ≤ 0.001 / R > 0.5 | coincide |
| ciprofloxacin | Acinetobacter spp. | S ≤ — / R > 1 | S ≤ 0.001 / R > 1 | coincide |
| ciprofloxacin | Staphylococcus aureus | S ≤ — / R > 2 | S. aureus: S ≤ (0.001) / R > (2); Coagulase-negative staphylococci: S ≤ (0.001) / R > (2) | coincide |
| ciprofloxacin | Haemophilus influenzae | S ≤ 0,03 / R > 0,03 | S ≤ 0.03 / R > 0.03 | coincide |
| ciprofloxacin | Stafilococchi coagulasi-negativi | S ≤ — / R > 2 | riga letta sul foglio | coincide |
| ciprofloxacin | Enterococcus spp. | S ≤ 4 / R > 4 | riga letta sul foglio | coincide |
| fosfomycin | Enterobacterales | S ≤ 8 / R > 8 | iv (infections originating from the urinary tract), E. coli: S ≤ 8 / R > 8; iv (other indications), E. coli: S ≤ Note / R > Note; iv, other Enterobacterales: S ≤ Note / R > Note; oral  (uncomplicated UTI only), E. coli: S ≤ 8 / R > 8 | coincide |
| dalbavancin | Staphylococcus aureus | S ≤ 0,25 / R > 0,25 | S ≤ 0.25 / R > 0.25 | coincide |
| dalbavancin | Stafilococchi coagulasi-negativi | S ≤ 0,25 / R > 0,25 | S ≤ 0.25 / R > 0.25 | coincide |
| dalbavancin | Streptococchi gruppi A, B, C, G | S ≤ 0,125 / R > 0,125 | S ≤ 0.125 / R > 0.125 | coincide |
| dalbavancin | Streptococchi viridanti | S ≤ 0,125 / R > 0,125 | S. anginosus group: S ≤ 0.125 / R > 0.125 | coincide |
| vancomycin | Staphylococcus aureus | S ≤ 2 / R > 2 | S. aureus: S ≤ 2 / R > 2; Coagulase-negative staphylococci: S ≤ 4 / R > 4 | coincide |
| vancomycin | Stafilococchi coagulasi-negativi | S ≤ 4 / R > 4 | S. aureus: S ≤ 2 / R > 2; Coagulase-negative staphylococci: S ≤ 4 / R > 4 | coincide |
| vancomycin | Enterococcus spp. | S ≤ 4 / R > 4 | E. faecalis and E. faecium: S ≤ 4 / R > 4; E. casseliflavus and  E. gallinarum: S ≤ - / R > -; other enterococci: S ≤ 4 / R > 4 | coincide |
| vancomycin | Streptococchi gruppi A, B, C, G | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| vancomycin | Streptococcus pneumoniae | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| vancomycin | Streptococchi viridanti | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| teicoplanin | Staphylococcus aureus | S ≤ 2 / R > 2 | S. aureus: S ≤ 2 / R > 2; Coagulase-negative staphylococci: S ≤ 4 / R > 4 | coincide |
| teicoplanin | Stafilococchi coagulasi-negativi | S ≤ 4 / R > 4 | S. aureus: S ≤ 2 / R > 2; Coagulase-negative staphylococci: S ≤ 4 / R > 4 | coincide |
| teicoplanin | Enterococcus spp. | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| teicoplanin | Streptococchi gruppi A, B, C, G | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| teicoplanin | Streptococcus pneumoniae | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| teicoplanin | Streptococchi viridanti | S ≤ 2 / R > 2 | S ≤ 2 / R > 2 | coincide |
| daptomycin | Staphylococcus aureus | S ≤ 1 / R > 1 | S. aureus: S ≤ 1 / R > 1; other staphylococci: S ≤ Note / R > Note | coincide |
| daptomycin | Streptococchi gruppi A, B, C, G | S ≤ 1 / R > 1 | S ≤ 1 / R > 1 | coincide |
| gentamicin | Enterobacterales | S ≤ 2 / R > 2 | (systemic infections): S ≤ (2) / R > (2); (infections originating from the urinary tract): S ≤ 2 / R > 2 | coincide |
| gentamicin | Acinetobacter spp. | S ≤ 4 / R > 4 | (systemic infections): S ≤ (4) / R > (4); (infections originating from the urinary tract): S ≤ 4 / R > 4 | coincide |
| gentamicin | Staphylococcus aureus | S ≤ 2 / R > 2 | S. aureus: S ≤ (2) / R > (2); Coagulase-negative staphylococci: S ≤ (2) / R > (2) | coincide, con nota d'uso nella scheda |
| gentamicin | Stafilococchi coagulasi-negativi | S ≤ 2 / R > 2 | riga letta sul foglio | coincide |
| amikacin | Enterobacterales | S ≤ 8 / R > 8 | (systemic infections): S ≤ (8) / R > (8); (infections originating from the urinary tract): S ≤ 8 / R > 8 | coincide |
| amikacin | Pseudomonas aeruginosa | S ≤ 16 / R > 16 | (systemic infections): S ≤ (16) / R > (16); (infections originating from the urinary tract): S ≤ 16 / R > 16 | coincide |
| amikacin | Acinetobacter spp. | S ≤ 8 / R > 8 | (systemic infections): S ≤ (8) / R > (8); (infections originating from the urinary tract): S ≤ 8 / R > 8 | coincide |
| amikacin | Staphylococcus aureus | S ≤ 16 / R > 16 | S. aureus: S ≤ (16) / R > (16); Coagulase-negative staphylococci: S ≤ (16) / R > (16) | coincide, con nota d'uso nella scheda |
| amikacin | Stafilococchi coagulasi-negativi | S ≤ 16 / R > 16 | riga letta sul foglio | coincide |
| tobramycin | Enterobacterales | S ≤ 2 / R > 2 | (systemic infections): S ≤ (2) / R > (2); (infections originating from the urinary tract): S ≤ 2 / R > 2 | coincide |
| tobramycin | Pseudomonas aeruginosa | S ≤ 2 / R > 2 | (systemic infections): S ≤ (2) / R > (2); (infections originating from the urinary tract): S ≤ 2 / R > 2 | coincide |
| tobramycin | Acinetobacter spp. | S ≤ 4 / R > 4 | (systemic infections): S ≤ (4) / R > (4); (infections originating from the urinary tract): S ≤ 4 / R > 4 | coincide |
| tobramycin | Staphylococcus aureus | S ≤ 2 / R > 2 | S. aureus: S ≤ (2) / R > (2); Coagulase-negative staphylococci: S ≤ (2) / R > (2) | coincide, con nota d'uso nella scheda |
| tobramycin | Stafilococchi coagulasi-negativi | S ≤ 2 / R > 2 | riga letta sul foglio | coincide |
| colistin | Enterobacterales | S ≤ 2 / R > 2 | S ≤ (2) / R > (2) | coincide, con nota d'uso nella scheda |
| colistin | Pseudomonas aeruginosa | S ≤ 4 / R > 4 | S ≤ (4) / R > (4) | coincide, con nota d'uso nella scheda |
| colistin | Acinetobacter spp. | S ≤ 2 / R > 2 | S ≤ (2) / R > (2) | coincide, con nota d'uso nella scheda |
| sulfamethoxazole-trimethoprim | Enterobacterales | S ≤ 0,5 / R > 0,5 | Enterobacterales except Serratia spp.: S ≤ 0.5 / R > 0.5; Serratia spp.: S ≤ 0.001 / R > 2 | coincide |
| sulfamethoxazole-trimethoprim | Acinetobacter spp. | S ≤ 0,5 / R > 0,5 | S ≤ 0.5 / R > 0.5 | coincide |
| sulfamethoxazole-trimethoprim | Stenotrophomonas maltophilia | S ≤ — / R > 2 | S ≤ 0.001 / R > 2 | coincide |
| sulfamethoxazole-trimethoprim | Staphylococcus aureus | S ≤ 0,5 / R > 0,5 | S ≤ 0.5 / R > 0.5 | coincide |
| sulfamethoxazole-trimethoprim | Stafilococchi coagulasi-negativi | S ≤ 0,5 / R > 0,5 | S ≤ 0.5 / R > 0.5 | coincide |
| sulfamethoxazole-trimethoprim | Streptococchi gruppi A, B, C, G | S ≤ 0,5 / R > 0,5 | S ≤ 0.5 / R > 0.5 | coincide |
| sulfamethoxazole-trimethoprim | Streptococcus pneumoniae | S ≤ 1 / R > 1 | S ≤ 1 / R > 1 | coincide |
| sulfamethoxazole-trimethoprim | Haemophilus influenzae | S ≤ 0,5 / R > 0,5 | S ≤ 0.5 / R > 0.5 | coincide |

Totale: 107 voci specie-correlate. Nessun valore S o R diverso da quello pubblicato.

### Note riportate nella scheda

- ATU (Area of Technical Uncertainty): piperacillina-tazobactam 16 e ciprofloxacina 0,5 sugli
  Enterobacterales, ceftarolina 1 e ceftobiprolo 2 su *S. aureus*.
- Valori fra parentesi (basati su ECOFF: EUCAST avverte di non riportare S o I, nota 12):
  colistina nei tre gruppi in cui compare; gentamicina, amikacina, tobramicina e ciprofloxacina
  sugli stafilococchi.
- Ciprofloxacina e levofloxacina negli enterococchi (4 mg/L): il limite alla sola cistite non
  complicata è scritto dentro la voce.

### Criteri di lettura

- Dalbavancina su *S. aureus* 0,25 mg/L: la riga del foglio *Staphylococcus* non qualifica la
  specie, quindi vale anche per i coagulasi-negativi. Lo 0,125 è degli streptococchi e del
  gruppo *S. anginosus*, ed è quello che la scheda usa per quei gruppi.
- Le righe con breakpoint fuori scala (0,001) sono rese con `S: null`, cioè nessuna categoria S:
  corrisponde alla nota 13 di EUCAST, "mai riportare S, solo I".
- I breakpoint di meningite (`R_men`) coincidono con le righe dedicate del foglio.

### Cefazolina, ceftriaxone e oxacillina

Per gli stafilococchi EUCAST non pubblica breakpoint di MIC per nessuna delle tre: la sensibilità si
deduce dalla cefoxitina, e cefazolina e ceftriaxone su stafilococchi meticillino-sensibili vanno
refertati come «sensibili, esposizione aumentata» (I). Le voci hanno quindi S e R nulli, e in terapia
empirica il referto usa l'ECOFF della fonte dei target (cefazolina 2, ceftriaxone 0,5, oxacillina
0,5 mg/L), dichiarandolo come ECOFF e non come breakpoint. Per gli streptococchi A, B, C e G la
sensibilità si deduce dalla penicillina e la fonte non dà un ECOFF: lì non c'è MIC predefinita.

| Molecola | Gruppo | S ≤ | R > | Nota |
| --- | --- | --- | --- | --- |
| Cefazolina | Enterobacterales | 0,001 | 4 | solo infezioni di origine urinaria, *E. coli* e *Klebsiella* spp. escluso *K. aerogenes*; nessuna categoria S |
| Ceftriaxone | Enterobacterales | 1 | 2 | meningite: R > 1 |
| Ceftriaxone | *S. pneumoniae* | 0,5 | 2 | endocardite e meningite: R > 0,5 |
| Ceftriaxone | Streptococchi viridanti | 0,5 | 0,5 | |
| Ceftriaxone | *H. influenzae* | 0,125 | 0,125 | |

Le voci di *N. gonorrhoeae*, *N. meningitidis*, *M. catarrhalis* e *K. kingae* del foglio EUCAST non
sono inserite: quei gruppi non esistono nel dataset dell'app.

### Breakpoint PK/PD non specie-correlati: non riportati

L'app fa scegliere solo gruppi di patogeni con un breakpoint clinico di specie (scelta del
servizio). EUCAST ha tolto i valori PK/PD dalle tabelle cliniche: nel foglio v16.1 restano in un
foglio nascosto intestato v14.0 (01/01/2024), e il foglio *PK/PD cut-off values* avverte di non
usarli al posto dei breakpoint clinici di specie quando questi mancano.

## Penetrazioni tissutali

Il dataset usa due basi, dichiarate nella colonna *Base* e nel campo `basis` di ogni voce.

**totale/totale**, C(sede, totale) / C(plasma, totale). Il rapporto al sito è C(plasma, totale) ×
Kp. Dove la regola del farmaco porta una frazione libera, la quota libera al sito si ottiene
moltiplicando per quella frazione.

**libero/libero**, C(sede, libera) / C(plasma, libera), dove la fonte misura il non legato su
entrambi i lati o pubblica il rapporto contro il plasma libero. Il referto parte allora dalla
quota libera del plasma: C(plasma, libera) × Kp. Riguarda cefazolina, ceftriaxone e oxacillina, per
cui il legame è alto e saturabile e fra le due basi corre un fattore 3-13, e le voci dove la fonte
pubblica il rapporto contro il plasma non legato: cefiderocolo (liquor ed ELF), ceftarolina (ELF),
ceftolozano (ELF), piperacillina nel liquor pediatrico, voriconazolo (cute). Per queste il valore
del dataset è quello pubblicato, senza conversioni.

### Matrice del sito

Liquor, ELF e dialisato peritoneale non hanno proteine in quantità apprezzabile: la concentrazione
misurata lì è già tutta libera. Per queste voci la colonna *Base* dice `total (liquido)` e il campo
`matrice` vale `fluido`. Il referto ne tiene conto: con un Kp totale/totale misurato in un liquido
la quota libera al sito è C(plasma, totale) × Kp, senza moltiplicare di nuovo per la frazione
libera del plasma, che la sottostimerebbe di 1/fu. Nelle voci da omogenato di tessuto la
moltiplicazione resta, perché l'omogenato contiene anche il farmaco legato e il sangue residuo.

La dichiarazione sposta un numero solo dove la regola del farmaco porta una frazione libera
(ceftazidima-avibactam, meropenem-vaborbactam, ceftobiprolo, ceftolozano, oxacillina e le due con
legame saturabile). Per piperacillina, meropenem, ceftazidima, cefepime, ampicillina, ceftarolina e
aztreonam-avibactam il target è sulla concentrazione totale e cambia solo l'etichetta stampata.

Che una voce sia su base libera o totale non cambia il rapporto con la MIC nel ramo a Css del
referto, perché C(plasma, totale) × Kp × fu e C(plasma, libera) × Kp sono lo stesso numero: cambia
la concentrazione stampata al sito e la sua dicitura.

La colonna qualità è quella della scheda. Dove la riga non dice altro, il controllo si è fermato a
coerenza interna e pertinenza della citazione.

### Amikacin (fu 0,95)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | estrapolato | 0,05 / 0,1 / 0,3 | total | 0,1 / 0,11 / 0,15 | Cerebrospinal Fluid Compartmental Pharmacokinetics of Amikacin in Neonates. Allegaert K, Scheers I, Adams E, et al. A… | estrapolazione dichiarata |
| Polmone / ELF | misurato | 0,12 / 0,3 / 0,57 | total | 0,12 / 0,17 / 0,35 | Quantification of Amikacin in Bronchial Epithelial Lining Fluid in Neonates. Tayman C, El-Attug MN, Adams E, et al. A… | coerenza e pertinenza |
| Osso | nessun dato | — | — | — | — | nessun dato |
| Cute / tessuti molli | misurato | 0,3 / 0,35 / 0,4 | total | 0,13 / 0,15 / 0,15 | Distribution of Amikacin in Serum, Muscle, and Fat in Children After a Single Intramuscular Injection. Daschner F, Re… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,53 / 0,53 / 0,71 | total | — | Comparative Penetration of Amikacin, Gentamicin, and Penicillin G Into Exudate Fluid in Experimental Sterile Peritoni… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | animale | 0,02 / 0,05 / 0,1 | total | — | Pharmacokinetics of Amikacin and Chloramphenicol in the Aqueous Humor of Rabbits. Mayers M, Rush D, Madu A, Motyl M, … | estrapolazione dichiarata |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Pharmacokinetics of Amikacin in Patients With Normal or Impaired Renal Function: Radioenzymatic Acetylation Assay. Pl… | coerenza e pertinenza |

### Ampicillin (fu 0,75)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,01 / 0,05 / 0,05 | total (liquido) | 0,05 / 0,2 / 0,33 | Ampicillin Pharmacokinetics During First Week of Life in Preterm and Term Neonates. Padari H, Soeorg H, Tasa T, et al… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,53 / 0,53 / 0,53 | total (liquido) | — | Ampicillin Pharmacokinetics During First Week of Life in Preterm and Term Neonates. Padari H, Soeorg H, Tasa T, et al… | coerenza e pertinenza |
| Osso | umano debole | 0,1 / 0,2 / 0,3 | total | — | Pharmacokinetics of Ampicillin, Sulbactam and Cefotiam in Patients Undergoing Orthopedic Surgery. Wildfeuer A, Mallwi… | estrapolazione dichiarata |
| Cute / tessuti molli | misurato | 0,7 / 0,75 / 1 | total | — | Pharmacokinetics of Ampicillin, Sulbactam, and Combined Ampicillin/Sulbactam in Subcutis, Muscle, and Plasma: A Micro… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,5 / 0,7 / 0,9 | total | — | Surviving Sepsis Campaign: International Guidelines for Management of Sepsis and Septic Shock 2021. Evans L, Rhodes A… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | umano debole | 0,05 / 0,1 / 0,2 | total | — | Microbiological Assay of Ampicillin in Serum and Aqueous Humor of Patients Given Ampicillin-Sulbactam Injection. Madh… | estrapolazione dichiarata |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Single-Dose Pharmacokinetics of Intravenous Ampicillin Plus Sulbactam in Healthy Elderly and Young Adult Subjects. Rh… | coerenza e pertinenza |

### Ampicillin + sulbactam (fu 0,75)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,01 / 0,05 / 0,05 | total (liquido) | 0,05 / 0,2 / 0,33 | Ampicillin Pharmacokinetics During First Week of Life in Preterm and Term Neonates. Padari H, Soeorg H, Tasa T, et al… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,53 / 0,53 / 0,53 | total (liquido) | — | Ampicillin Pharmacokinetics During First Week of Life in Preterm and Term Neonates. Padari H, Soeorg H, Tasa T, et al… | coerenza e pertinenza |
| Osso | umano debole | 0,1 / 0,2 / 0,3 | total | — | Pharmacokinetics of Ampicillin, Sulbactam and Cefotiam in Patients Undergoing Orthopedic Surgery. Wildfeuer A, Mallwi… | estrapolazione dichiarata |
| Cute / tessuti molli | misurato | 0,7 / 0,75 / 1 | total | — | Pharmacokinetics of Ampicillin, Sulbactam, and Combined Ampicillin/Sulbactam in Subcutis, Muscle, and Plasma: A Micro… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,5 / 0,7 / 0,9 | total | — | Surviving Sepsis Campaign: International Guidelines for Management of Sepsis and Septic Shock 2021. Evans L, Rhodes A… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | umano debole | 0,05 / 0,1 / 0,2 | total | — | Microbiological Assay of Ampicillin in Serum and Aqueous Humor of Patients Given Ampicillin-Sulbactam Injection. Madh… | estrapolazione dichiarata |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Single-Dose Pharmacokinetics of Intravenous Ampicillin Plus Sulbactam in Healthy Elderly and Young Adult Subjects. Rh… | coerenza e pertinenza |

### Aztreonam + avibactam (fu 0,62)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,03 / 0,08 / 0,1 | total (liquido) | 0,1 / 0,17 / 0,2 | Clinical Pharmacokinetics of Aztreonam. An Update. Mattie H. Clinical Pharmacokinetics. 1994;26(2):99-106. doi:10.216… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,1 / 0,2 / 0,3 | total | — | The Pharmacokinetics of Aztreonam and Penetration Into the Bronchial Secretions of Critically Ill Patients. Boccazzi … | coerenza e pertinenza |
| Osso | misurato | 0,1 / 0,2 / 0,3 | total | — | Aztreonam Concentrations in Human Tissues Obtained During Thoracic and Gynecologic Surgery. Beam TR, Galask RP, Fried… | coerenza e pertinenza |
| Cute / tessuti molli | misurato | 0,3 / 0,5 / 0,7 | total | — | Aztreonam Concentrations in Human Tissues Obtained During Thoracic and Gynecologic Surgery. Beam TR, Galask RP, Fried… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,2 / 0,4 / 0,7 | total | — | Microdialysis Study of Aztreonam-Avibactam Distribution in Peritoneal Fluid and Muscle of Rats With or Without Experi… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | animale | 0,03 / 0,1 / 0,15 | total | — | Pharmacokinetics of Aztreonam in Rabbit Eyes. Barza M, McCue M. Antimicrobial Agents and Chemotherapy. 1983;24(4):468… | estrapolazione dichiarata |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Clinical Pharmacokinetics of Aztreonam. An Update. Mattie H. Clinical Pharmacokinetics. 1994;26(2):99-106. doi:10.216… | coerenza e pertinenza |

### Cefazolin (fu 0,24)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,09 / 0,18 / 0,35 | libero/libero | — | Should We Reconsider Cefazolin for Treating Staphylococcal Meningitis? A Retrospective Analysis of Cefazolin and C… | fonte letta |
| Polmone / ELF | nessun dato | — | — | — | — | nessun dato |
| Osso | misurato | 0,18 / 0,25 / 0,5 | libero/libero | — | Antibiotic Penetration Into Bone and Joints: An Updated Review. Thabit AK, Fatani DF, Bamakhrama MS, et al. Intern… | fonte letta |
| Cute / tessuti molli | misurato | 0,7 / 1 / 1,41 | libero/libero | — | Reduced Subcutaneous Tissue Distribution of Cefazolin in Morbidly Obese Versus Non-Obese Patients Determined Using… | fonte letta |
| Addome / peritoneo | nessun dato | — | — | — | — | nessun dato |
| Occhio (umor acqueo / vitreo) | estrapolato | — | — | — | Pharmacokinetics of the Penicillins in Man. Barza M, Weinstein L. Clinical Pharmacokinetics. 1976;1(4):297-308 | estrapolazione dichiarata |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Should We Reconsider Cefazolin for Treating Staphylococcal Meningitis? A Retrospective Analysis of Cefazolin and C… | fonte letta |

### Cefepime (fu 0,8)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,08 / 0,1 / 0,2 | total (liquido) | 0,1 / 0,15 / 0,22 | Advances in Treatment of Bacterial Meningitis. van de Beek D, Brouwer MC, Thwaites GE, Tunkel AR. Lancet (London, Eng… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,2 / 0,39 / 0,4 | total (liquido) | — | Comparison of 99mTc-Dtpa and Urea for Measuring Cefepime Concentrations in Epithelial Lining Fluid. Bayat S, Louchahi… | coerenza e pertinenza |
| Osso | nessun dato | — | — | — | — | nessun dato |
| Cute / tessuti molli | umano debole | 0,5 / 0,66 / 0,8 | total | — | Pais GM, et al. Clinical Pharmacokinetics and Pharmacodynamics of Cefepime (review). Clin Pharmacokinet. 2022;61:929-… | estrapolazione dichiarata |
| Addome / peritoneo | misurato | 0,5 / 0,66 / 0,66 | total | — | Okamoto MP, et al. Analysis of Cefepime Tissue Penetration Into Human Appendix (peritoneal fluid/plasma 0.66; inflame… | fonte letta (Okamoto 1991, PMID 1745620) |
| Occhio (umor acqueo / vitreo) | misurato | 0,02 / 0,04 / 0,06 | total | — | Intravitreal Penetration of Cefepime After Systemic Administration to Humans. Aras C, Ozdamar A, Ozturk R, Karacorlu … | coerenza e pertinenza |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Clinical Pharmacokinetics and Pharmacodynamics of Cefepime. Pais GM, Chang J, Barreto EF, et al. Clinical Pharmacokin… | coerenza e pertinenza |

### Cefiderocol (fu 0,42)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,33 / 0,5 / 0,68 | libero/libero | — | Plasma and Cerebrospinal Fluid Concentrations of Cefiderocol During Successful Treatment of Carbapenem-Resistant Acin… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,21 / 0,34 / 0,55 | libero/libero | — | Intrapulmonary Pharmacokinetic Profile of Cefiderocol in Mechanically Ventilated Patients With Pneumonia. Katsube T, … | coerenza e pertinenza |
| Osso | caso singolo | 0,05 / 0,1 / 0,2 | total | — | Bone and Skin/Subcutaneous Tissue Concentrations of Cefiderocol During Treatment of Extensively Drug-Resistant Pseudo… | estrapolazione dichiarata |
| Cute / tessuti molli | misurato | 0,42 / 0,45 / 0,45 | total | — | Target-Site Cefiderocol Pharmacokinetics in Soft Tissues of Healthy Volunteers. Sanz-Codina M, van Os W, Pham AD, et … | coerenza e pertinenza |
| Addome / peritoneo | nessun dato | — | — | — | — | nessun dato |
| Occhio (umor acqueo / vitreo) | estrapolato | 0,02 / 0,05 / 0,1 | total | — | Intraocular Penetration of Systemic Antibiotics in Eyes With Penetrating Ocular Injury. Ahmed S, Kuruvilla O, Yee DC,… | estrapolazione dichiarata |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Pharmacokinetic and Pharmacodynamic Profiles of Cefiderocol, a Novel Siderophore Cephalosporin. Katsube T, Echols R, … | coerenza e pertinenza |

### Ceftaroline (fu 0,8)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,02 / 0,05 / 0,094 | total (liquido) | — | Cerebrospinal Fluid Concentrations of Ceftaroline and Ceftazidime/Avibactam in Healthy Volunteers: Pharmacokinetics a… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,19 / 0,23 / 0,29 | libero/libero | — | Penetration of Ceftaroline Into the Epithelial Lining Fluid of Healthy Adult Subjects. Riccobene TA, Pushkin R, Jando… | coerenza e pertinenza |
| Osso | estrapolato | 0,1 / 0,15 / 0,3 | total | — | Efficacy of the New Cephalosporin Ceftaroline in the Treatment of Experimental Methicillin-Resistant Staphylococcus A… | nessuno studio osseo umano trovato; estrapolazione di classe |
| Cute / tessuti molli | misurato | 0,53 / 0,56 / 0,6 | total | — | Population Pharmacokinetic Modeling and Probability of Target Attainment of Ceftaroline in Brain and Soft Tissues. He… | coerenza e pertinenza |
| Addome / peritoneo | nessun dato | — | — | — | — | nessun dato |
| Occhio (umor acqueo / vitreo) | nessun dato | — | — | — | — | nessun dato |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Phase 2 Study of the Safety, Pharmacokinetics and Efficacy of Ceftaroline Fosamil in Neonates and Very Young Infants … | coerenza e pertinenza |

### Ceftazidime (fu 0,9)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,05 / 0,2 / 0,59 | total (liquido) | — | Pharmacokinetics and Tissue Penetration of Ceftazidime: Studies on Lymph, Aqueous Humour, Skin Blister, Cerebrospinal… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,2 / 0,3 / 0,35 | total (liquido) | — | Lung Concentrations of Ceftazidime Administered by Continuous Versus Intermittent Infusion in Patients With Ventilato… | coerenza e pertinenza |
| Osso | misurato | 0,15 / 0,2 / 0,3 | total | — | Pharmacokinetic Study of Ceftazidime in Bone and Serum of Patients Undergoing Hip and Knee Arthroplasty. Leigh DA, Gr… | coerenza e pertinenza |
| Cute / tessuti molli | misurato | 0,8 / 0,95 / 1 | total | — | Pharmacokinetics and Tissue Penetration of Ceftazidime: Studies on Lymph, Aqueous Humour, Skin Blister, Cerebrospinal… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,5 / 0,7 / 0,9 | total | — | Pharmacokinetic Studies of Ceftazidime in Serum, Bone, Bile, Tissue Fluid and Peritoneal Fluid. Wittmann DH, Schassan… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | misurato | 0,1 / 0,19 / 0,19 | total | — | Pharmacokinetics and Tissue Penetration of Ceftazidime: Studies on Lymph, Aqueous Humour, Skin Blister, Cerebrospinal… | coerenza e pertinenza |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Pharmacokinetics and Tissue Penetration of Ceftazidime: Studies on Lymph, Aqueous Humour, Skin Blister, Cerebrospinal… | coerenza e pertinenza |

### Ceftazidime + avibactam (fu 0,9)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,05 / 0,2 / 0,59 | total (liquido) | — | Pharmacokinetics and Tissue Penetration of Ceftazidime: Studies on Lymph, Aqueous Humour, Skin Blister, Cerebrospinal… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,2 / 0,3 / 0,35 | total (liquido) | — | Lung Concentrations of Ceftazidime Administered by Continuous Versus Intermittent Infusion in Patients With Ventilato… | coerenza e pertinenza |
| Osso | misurato | 0,15 / 0,2 / 0,3 | total | — | Pharmacokinetic Study of Ceftazidime in Bone and Serum of Patients Undergoing Hip and Knee Arthroplasty. Leigh DA, Gr… | coerenza e pertinenza |
| Cute / tessuti molli | misurato | 0,8 / 0,95 / 1 | total | — | Pharmacokinetics and Tissue Penetration of Ceftazidime: Studies on Lymph, Aqueous Humour, Skin Blister, Cerebrospinal… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,5 / 0,7 / 0,9 | total | — | Pharmacokinetic Studies of Ceftazidime in Serum, Bone, Bile, Tissue Fluid and Peritoneal Fluid. Wittmann DH, Schassan… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | misurato | 0,1 / 0,19 / 0,19 | total | — | Pharmacokinetics and Tissue Penetration of Ceftazidime: Studies on Lymph, Aqueous Humour, Skin Blister, Cerebrospinal… | coerenza e pertinenza |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Pharmacokinetics and Tissue Penetration of Ceftazidime: Studies on Lymph, Aqueous Humour, Skin Blister, Cerebrospinal… | coerenza e pertinenza |

### Ceftobiprole (fu 0,84)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | caso singolo | 0,02 / 0,12 / 0,37 | total (liquido) | — | A Case Report of Treatment of a Streptococcal Brain Abscess With Ceftobiprole Supported by the Measurement of Drug Le… | estrapolazione dichiarata |
| Polmone / ELF | misurato | 0,15 / 0,25 / 0,3 | total (liquido) | — | Identifying Exposure Targets for Treatment of Staphylococcal Pneumonia With Ceftobiprole. Rodvold KA, Nicolau DP, Lod… | coerenza e pertinenza |
| Osso | estrapolato | 0,1 / 0,15 / 0,3 | total | — | Efficacies of Ceftobiprole Medocaril and Comparators in a Rabbit Model of Osteomyelitis Due to Methicillin-Resistant … | nessuno studio osseo umano trovato; estrapolazione di classe |
| Cute / tessuti molli | misurato | 0,41 / 0,55 / 0,6 | total | — | Soft-Tissue Penetration of Ceftobiprole in Healthy Volunteers Determined by in Vivo Microdialysis. Barbour A, Schmidt… | coerenza e pertinenza |
| Addome / peritoneo | nessun dato | — | — | — | — | nessun dato |
| Occhio (umor acqueo / vitreo) | nessun dato | — | — | — | — | nessun dato |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Pharmacokinetics and Pharmacodynamics of Ceftobiprole, an Anti-Mrsa Cephalosporin With Broad-Spectrum Activity. Murth… | coerenza e pertinenza |

### Ceftolozane + tazobactam (fu 0,82)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,15 / 0,2 / 0,83 | total (liquido) | — | Cerebrospinal Fluid Penetration of Ceftolozane-Tazobactam in Critically Ill Patients With an Indwelling External Vent… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,5 / 0,5 / 0,63 | libero/libero | — | Caro L, et al. Lung Penetration, Bronchopulmonary PK/PD and Safety of 3 g Ceftolozane/Tazobactam in Ventilated Critic… | fonte letta; base libero/libero convertita con fu |
| Osso | estrapolato | 0,1 / 0,15 / 0,3 | total | — | Antibiotic Penetration Into Bone and Joints: An Updated Review. Thabit AK, Fatani DF, Bamakhrama MS, et al. Internati… | nessuno studio osseo umano trovato; estrapolazione di classe |
| Cute / tessuti molli | misurato | 0,62 / 0,66 / 0,75 | total | — | Plasma and Soft Tissue Pharmacokinetics of Ceftolozane/Tazobactam in Healthy Volunteers After Single and Multiple Int… | fonte letta; base libero/libero convertita con fu |
| Addome / peritoneo | misurato | 0,74 / 1,15 / 1,15 | total | — | Ceftolozane-Tazobactam Pharmacokinetics in the Abdominal Tissue of Patients Undergoing Lower Gastrointestinal Surgery… | fonte letta (Yoshimura 2023) |
| Occhio (umor acqueo / vitreo) | nessun dato | — | — | — | — | nessun dato |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Pharmacokinetics and Safety of Single Intravenous Doses of Ceftolozane/Tazobactam in Children With Proven or Suspecte… | coerenza e pertinenza |

### Ceftriaxone (fu 0,076)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,06 / 0,2 / 0,69 | libero/libero | 0,06 / 0,2 / 0,69 | Population Pharmacokinetic Modeling of Ceftriaxone in Cerebrospinal Fluid in Children: Should We Be Using Once- or… | fonte letta |
| Polmone / ELF | estrapolato | — | — | — | In Vitro Activity of Human-Simulated Epithelial Lining Fluid Exposures of Ceftaroline, Ceftriaxone, and Vancomycin… | estrapolazione dichiarata |
| Osso | misurato | 0,08 / 0,24 / 1,12 | libero/libero | — | Ceftriaxone Bone Penetration in Patients With Septic Non-Union of the Tibia. Garazzino S, Aprato A, Baietto L, et … | fonte letta |
| Cute / tessuti molli | nessun dato | — | — | — | Concentrations in Plasma and Tissue Penetration of Ceftriaxone and Ornidazole During Liver Transplantation. Steib … | nessun dato |
| Addome / peritoneo | misurato | 0,09 / 0,1 / 0,11 | libero/libero | — | Concentrations in Plasma and Tissue Penetration of Ceftriaxone and Ornidazole During Liver Transplantation. Steib … | fonte letta |
| Occhio (umor acqueo / vitreo) | umano debole | 0,05 / 0,1 / 0,15 | libero/libero | — | Ceftriaxone. A New Cephalosporin With Aqueous Humor Levels Effective Against Enterobacteriaceae. Axelrod JL, Newto… | fonte letta |
| Urine | indice urinario | 5 / 15 / 50 | urinary | — | High-Dose Ceftriaxone for Bacterial Meningitis and Optimization of Administration Scheme Based on Nomogram. Grégoi… | fonte letta |

### Ciprofloxacin (fu 0,7)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,09 / 0,3 / 0,4 | total | 0,4 / 0,48 / 0,48 | Advances in Treatment of Bacterial Meningitis. van de Beek D, Brouwer MC, Thwaites GE, Tunkel AR. Lancet (London, Eng… | coerenza e pertinenza |
| Polmone / ELF | umano debole | 0,57 / 1,16 / 1,75 | total | — | Pharmacokinetics of Ciprofloxacin and Its Penetration Into Bronchial Secretions of Mechanically Ventilated Patients W… | fonte letta; **punto aperto**: intervallo 1,0-4,0 con basi diverse |
| Osso | nessun dato | — | — | — | — | nessun dato |
| Cute / tessuti molli | misurato | 0,38 / 0,7 / 0,97 | total | — | Target Site Concentrations of Ciprofloxacin After Single Intravenous and Oral Doses. Brunner M, Stabeta H, Möller JG,… | coerenza e pertinenza |
| Addome / peritoneo | nessun dato | — | — | — | — | nessun dato |
| Occhio (umor acqueo / vitreo) | misurato | 0,06 / 0,17 / 0,23 | total | — | Pharmacokinetics of Ciprofloxacin in the Human Eye: A Clinical Study and Population Pharmacokinetic Analysis. Morlet … | coerenza e pertinenza |
| Urine | indice urinario | 5 / 12 / 40 | urinary | — | Developing Tailored Dosing Recommendations for Ciprofloxacin in Critically Ill Children Using a Population Approach B… | coerenza e pertinenza |

### Colistin (fu 0,5)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,05 / 0,08 / 0,11 | total | 0,05 / 0,055 / 0,057 | Serum and Cerebrospinal Fluid Levels of Colistin in Pediatric Patients. Antachopoulos C, Karvanen M, Iosifidis E, et … | coerenza e pertinenza |
| Polmone / ELF | umano debole | 0 / 0,02 / 0,05 | total | — | Steady-State Pharmacokinetics and BAL Concentration of Colistin in Critically Ill Patients After IV Colistin Methanes… | estrapolazione dichiarata |
| Osso | estrapolato | 0,05 / 0,1 / 0,2 | total | — | **Preterm neonates (A Systematic Review of Pharmacokinetic Studies of Colistin and Polymyxin B in Adult Populations. … | estrapolazione dichiarata |
| Cute / tessuti molli | umano debole | 0,05 / 0,15 / 0,3 | total | — | Feasibility of Microdialysis for Determination of Protein Binding and Target Site Pharmacokinetics of Colistin in Viv… | estrapolazione dichiarata |
| Addome / peritoneo | estrapolato | 0,05 / 0,1 / 0,2 | total | — | Pharmacokinetics of Colistin Methanesulfonate and Formed Colistin in End-Stage Renal Disease Patients Receiving Conti… | estrapolazione dichiarata |
| Occhio (umor acqueo / vitreo) | animale | 0,002 / 0,06 / 0,1 | total | — | Ocular Penetration of Intravenously Administered Colistin in Rabbit Uveitis Model. Ozcimen M, Ozcimen S, Sakarya Y, e… | estrapolazione dichiarata |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Pharmacokinetics of Colistin Following a Single Dose of Intravenous Colistimethate Sodium in Critically Ill Neonates.… | coerenza e pertinenza |

### Cotrimoxazole (fu 0,5)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,12 / 0,2 / 0,53 | total | 0,5 / 0,55 / 0,6 | Pharmacokinetics of Trimethoprim and Sulfamethoxazole in Serum and Cerebrospinal Fluid of Adult Patients With Normal … | coerenza e pertinenza |
| Polmone / ELF | nessun dato | — | — | — | — | nessun dato |
| Osso | indiretto | 0,2 / 0,3 / 0,3 | total | — | Antibiotic Penetration Into Bone and Joints: An Updated Review. Thabit AK, Fatani DF, Bamakhrama MS, et al. Internati… | estrapolazione dichiarata |
| Cute / tessuti molli | misurato | 0,23 / 0,6 / 1,2 | total | — | Sulfonamide and Trimethoprim Concentrations in Human Serum and Skin Blister Fluid. Bruun JN, Ostby N, Bredesen JE, Ki… | coerenza e pertinenza |
| Addome / peritoneo | nessun dato | — | — | — | — | nessun dato |
| Occhio (umor acqueo / vitreo) | misurato | 0,15 / 0,3 / 0,44 | total | — | Vitreous and Aqueous Penetration of Orally Administered Trimethoprim-Sulfamethoxazole Combination in Humans. Feiz V, … | coerenza e pertinenza |
| Urine | indice urinario | 2 / 4 / 15 | urinary | — | Pharmacology of Trimethoprim-Sulfamethoxazole in Newborn Infants. Springer C, Eyal F, Michel J. The Journal of Pediat… | coerenza e pertinenza |

### Dalbavancin (fu 0,07)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | umano debole | 0 / 0,02 / 0,05 | total | — | Clinical Pharmacokinetics and Pharmacodynamics of Dalbavancin. Molina KC, Miller MA, Mueller SW, et al. Clinical Phar… | estrapolazione dichiarata |
| Polmone / ELF | misurato | 0,2 / 0,36 / 0,36 | total | — | Epithelial Lining Fluid and Plasma Concentrations of Dalbavancin in Healthy Adults After a Single 1,500-Milligram Inf… | coerenza e pertinenza |
| Osso | misurato | 0,01 / 0,02 / 0,05 | total | — | Clinical Pharmacokinetics and Pharmacodynamics of Dalbavancin. Molina KC, Miller MA, Mueller SW, et al. Clinical Phar… | coerenza e pertinenza |
| Cute / tessuti molli | indiretto | 0,44 / 0,6 / 0,64 | total | — | Dash RP, et al. Review of the Pharmacokinetics of Dalbavancin. Infect Dis (Lond). 2017;49:483-492. | estrapolazione dichiarata |
| Addome / peritoneo | misurato | 0,05 / 0,05 / 0,05 | total | — | Intravenous and Intraperitoneal Pharmacokinetics of Dalbavancin in Peritoneal Dialysis Patients. Van Matre ET, Teitel… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | nessun dato | — | — | — | — | nessun dato |
| Urine | indice urinario | 5 / 12 / 40 | urinary | — | Clinical Pharmacokinetics and Pharmacodynamics of Dalbavancin. Molina KC, Miller MA, Mueller SW, et al. Clinical Phar… | coerenza e pertinenza |

### Daptomycin (fu 0,08)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,005 / 0,02 / 0,115 | total | — | Penetration of Daptomycin in Cerebrospinal Fluid During Pneumococcal Meningitis. Chavanet P, Matheux A, Sixt T, et al… | coerenza e pertinenza |
| Polmone / ELF | presente ma inattivato | 0,5 / 0,68 / 0,9 | total | — | Pharmacokinetics and Inflammatory Fluid Penetration of Intravenous Daptomycin in Volunteers. Wise R, Gee T, Andrews J… | coerenza e pertinenza |
| Osso | misurato | 0,09 / 0,12 / 0,12 | total | — | Penetration of Daptomycin Into Bone and Synovial Fluid in Joint Replacement. Montange D, Berthier F, Leclerc G, et al… | coerenza e pertinenza |
| Cute / tessuti molli | misurato | 0,5 / 0,68 / 0,9 | total | — | Pharmacokinetics and Inflammatory Fluid Penetration of Intravenous Daptomycin in Volunteers. Wise R, Gee T, Andrews J… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,06 / 0,06 / 0,06 | total | — | Pharmacokinetics and Pharmacodynamics of Intravenous Daptomycin During Continuous Ambulatory Peritoneal Dialysis. Car… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | misurato | 0,1 / 0,28 / 0,28 | total | — | Daptomycin Versus Vancomycin in a Methicillin-Resistant Staphylococcus Aureus Endophthalmitis Rabbit Model: Bacterici… | coerenza e pertinenza |
| Urine | indice urinario | 5 / 12 / 40 | urinary | — | Clinical Pharmacokinetics of Daptomycin. Gregoire N, Chauzy A, Buyck J, et al. Clinical Pharmacokinetics. 2021;60(3):… | coerenza e pertinenza |

### Fluconazole (fu 0,88)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,5 / 0,8 / 0,9 | total | — | Population Pharmacokinetics and Cerebrospinal Fluid Penetration of Fluconazole in Adults With Cryptococcal Meningitis… | coerenza e pertinenza |
| Polmone / ELF | misurato | 1 / 1 / 1 | total | — | Penetration of Anti-Infective Agents Into Pulmonary Epithelial Lining Fluid: Focus on Antifungal, Antitubercular and … | coerenza e pertinenza |
| Osso | nessun dato | — | — | — | — | nessun dato |
| Cute / tessuti molli | misurato | 0,4 / 0,46 / 0,52 | total | — | In Vivo Microdialysis to Determine Subcutaneous Interstitial Fluid Penetration and Pharmacokinetics of Fluconazole in… | coerenza e pertinenza |
| Addome / peritoneo | umano debole | 0,7 / 0,85 / 1 | total | — | Clinical Pharmacokinetics of Fluconazole. Debruyne D, Ryckelynck JP. Clinical Pharmacokinetics. 1993;24(1):10-27. doi… | estrapolazione dichiarata |
| Occhio (umor acqueo / vitreo) | misurato | 0,7 / 0,8 / 0,8 | total | — | Fluconazole: Comparison of Pharmacokinetics, Therapy and in Vitro Susceptibility. Wildfeuer A, Laufen H, Schmalreck A… | coerenza e pertinenza |
| Urine | indice urinario | 10 / 10 / 10 | urinary | — | Clinical Pharmacokinetics of Fluconazole. Debruyne D, Ryckelynck JP. Clinical Pharmacokinetics. 1993;24(1):10-27. doi… | coerenza e pertinenza; indice urinario |

### Fosfomycin (fu 1)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,36 / 0,46 / 0,59 | total | 0,27 / 0,32 / 0,41 | IV and Oral Fosfomycin Pharmacokinetics in Neonates With Suspected Clinical Sepsis. Kane Z, Gastine S, Obiero C, et a… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,31 / 0,53 / 0,63 | total | — | Evaluation of the Safety Profile and Intrapulmonary Pharmacokinetics of Intravenous Fosfomycin in Healthy Adults. Boo… | coerenza e pertinenza |
| Osso | misurato | 0,43 / 0,43 / 0,43 | total | — | High Fosfomycin Concentrations in Bone and Peripheral Soft Tissue in Diabetic Patients Presenting With Bacterial Foot… | coerenza e pertinenza |
| Cute / tessuti molli | misurato | 0,48 / 0,74 / 1,27 | total | — | Distribution and Antimicrobial Activity of Fosfomycin in the Interstitial Fluid of Human Soft Tissues. Frossard M, Jo… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,22 / 0,22 / 0,22 | total | — | Pharmacokinetics of Intraperitoneal and Intravenous Fosfomycin in Automated Peritoneal Dialysis Patients Without Peri… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | nessun dato | — | — | — | — | nessun dato |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Clinical Significance of the Pharmacokinetic and Pharmacodynamic Characteristics of Fosfomycin for the Treatment of P… | coerenza e pertinenza |

### Gentamicin (fu 0,9)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | nessun dato | — | — | — | — | nessun dato |
| Polmone / ELF | misurato | 0,3 / 0,4 / 0,51 | total | — | Penetration of Gentamicin Into the Alveolar Lining Fluid of Critically Ill Patients With Ventilator-Associated Pneumo… | coerenza e pertinenza |
| Osso | umano debole | 0,2 / 0,3 / 0,5 | total | — | Bone Penetration of Intravenous Flucloxacillin and Gentamicin as Antibiotic Prophylaxis During Total Hip and Knee Art… | estrapolazione dichiarata |
| Cute / tessuti molli | misurato | 0,39 / 0,5 / 0,6 | total | — | Gentamicin Concentrations in Human Subcutaneous Tissue. Lorentzen H, Kallehave F, Kolmos HJ, et al. Antimicrobial Age… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,5 / 0,68 / 0,68 | total | — | Peritoneal Fluid Concentrations of Gentamicin in Patients With Spontaneous Bacterial Peritonitis. Richey GD, Schleupn… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | misurato | 0,019 / 0,03 / 0,052 | total | — | Intraocular Penetration of Gentamicin After Once-Daily Aminoglycoside Dosing. Fiscella RG, Gieser J, Phillpotts B, et… | coerenza e pertinenza |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Determinants of Gentamicin Concentrations in Critically Ill Patients: A Population Pharmacokinetic Analysis. Hodiamon… | coerenza e pertinenza |

### Isavuconazole (fu 0,016)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,016 / 0,1 / 0,31 | total | — | Pharmacokinetics of Isavuconazole at Different Target Sites in Healthy Volunteers After Single and Multiple Intraveno… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,21 / 0,29 / 0,45 | total | — | Pharmacokinetics of Isavuconazole at Different Target Sites in Healthy Volunteers After Single and Multiple Intraveno… | coerenza e pertinenza |
| Osso | estrapolato | 0,2 / 0,5 / 1 | total | — | Tissue Distribution and Elimination of Isavuconazole Following Single and Repeat Oral-Dose Administration of Isavucon… | estrapolazione dichiarata |
| Cute / tessuti molli | nessun dato | — | — | — | — | nessun dato |
| Addome / peritoneo | umano debole | 0,3 / 0,5 / 0,8 | total | — | Bronchopulmonary Penetration of Isavuconazole in Lung Transplant Recipients. Caballero-Bermejo AF, Darnaude-Ximénez I… | estrapolazione dichiarata |
| Occhio (umor acqueo / vitreo) | animale | 0,05 / 0,2 / 0,5 | total | — | Tissue Distribution and Elimination of Isavuconazole Following Single and Repeat Oral-Dose Administration of Isavucon… | estrapolazione dichiarata |
| Urine | indice urinario | 0,5 / 1,5 / 5 | urinary | — | Pettit NN, Carver PL. Isavuconazole (review: >99% protein bound, hepatic metabolism, Vd 304-494 L). Ann Pharmacother.… | coerenza e pertinenza |

### Levofloxacin (fu 0,69)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,47 / 0,71 / 0,99 | total | — | Levofloxacin Disposition in Cerebrospinal Fluid in Patients With External Ventriculostomy. Pea F, Pavan F, Nascimben … | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,9 / 1,1 / 1,3 | total | — | Steady-State Plasma and Bronchopulmonary Concentrations of Intravenous Levofloxacin and Azithromycin in Healthy Adult… | coerenza e pertinenza |
| Osso | misurato | 0,5 / 1 / 1,2 | total | — | Diffusion of Levofloxacin Into Bone and Synovial Tissues. Rimmelé T, Boselli E, Breilh D, et al. The Journal of Antim… | coerenza e pertinenza |
| Cute / tessuti molli | misurato | 0,9 / 1,5 / 2 | total | — | Open-Label Crossover Study to Determine Pharmacokinetics and Penetration of Two Dose Regimens of Levofloxacin Into In… | coerenza e pertinenza |
| Addome / peritoneo | nessun dato | — | — | — | — | nessun dato |
| Occhio (umor acqueo / vitreo) | misurato | 0,17 / 0,28 / 0,57 | total | — | Penetration of Levofloxacin Into the Anterior Chamber (Aqueous Humour) of the Human Eye After Intravenous Administrat… | coerenza e pertinenza |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Individualised Antibiotic Dosing for Patients Who Are Critically Ill: Challenges and Potential Solutions. Roberts JA,… | coerenza e pertinenza |

### Linezolid (fu 0,69)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,37 / 0,6 / 0,92 | total | — | Pharmacokinetic and Pharmacodynamic Profile of Linezolid in Healthy Volunteers and Patients With Gram-Positive Infect… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,9 / 1 / 1,3 | total | — | Pharmacokinetic/Pharmacodynamic Parameters of Linezolid in the Epithelial Lining Fluid of Patients With Sepsis. Wu C,… | coerenza e pertinenza |
| Osso | misurato | 0,14 / 0,45 / 0,95 | total | — | Penetration of Linezolid Into Bone Tissue 24 H After Administration in Patients With Multidrug-Resistant Spinal Tuber… | coerenza e pertinenza |
| Cute / tessuti molli | misurato | 0,9 / 0,9 / 0,97 | total | — | Determination of Tissue Penetration and Pharmacokinetics of Linezolid in Patients With Diabetic Foot Infections Using… | fonte letta; base libero/libero convertita con fu |
| Addome / peritoneo | estrapolato | 0,6 / 0,8 / 1 | total | — | Penetration of Linezolid Into the Pleural Cavity in Critically Ill Patients With Proven or Suspected Gram-Positive Ba… | estrapolazione dichiarata |
| Occhio (umor acqueo / vitreo) | misurato | 0,43 / 0,6 / 1 | total | — | Penetration of Linezolid Into the Anterior Chamber (Aqueous Humor) of the Human Eye After Intravenous Administration.… | coerenza e pertinenza |
| Urine | indice urinario | 5 / 12 / 40 | urinary | — | Clinical Pharmacokinetics of Linezolid, a Novel Oxazolidinone Antibacterial. Stalker DJ, Jungbluth GL. Clinical Pharm… | coerenza e pertinenza |

### Meropenem (fu 0,98)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,02 / 0,05 / 0,1 | total (liquido) | 0,08 / 0,2 / 0,4 | Meropenem Population Pharmacokinetics and Simulations in Plasma, Cerebrospinal Fluid, and Brain Tissue. Alshaer MH, B… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,34 / 0,5 / 0,62 | total | — | Target Site Pharmacokinetics of Meropenem: Measurement in Human Explanted Lung Tissue by Bronchoalveolar Lavage, Micr… | coerenza e pertinenza |
| Osso | estrapolato | 0,1 / 0,2 / 0,3 | total | — | Antibiotic Penetration Into Bone and Joints: An Updated Review. Thabit AK, Fatani DF, Bamakhrama MS, et al. Internati… | estrapolazione dichiarata |
| Cute / tessuti molli | misurato | 0,5 / 0,72 / 0,72 | total | — | Population Pharmacokinetics and Target Attainment of Meropenem in Plasma and Tissue of Morbidly Obese Patients After … | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,7 / 0,94 / 0,94 | total | — | Population Pharmacokinetics and Target Attainment of Meropenem in Plasma and Tissue of Morbidly Obese Patients After … | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | misurato | 0,05 / 0,1 / 0,15 | total | — | Penetration and Decay of Meropenem Into the Human Aqueous Humor and Vitreous. Schauersberger J, Amon M, Wedrich A, et… | coerenza e pertinenza |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Population PK/PD Modelling of Meropenem in Preterm Newborns Based on Therapeutic Drug Monitoring Data. Zyryanov S, Bo… | coerenza e pertinenza |

### Meropenem + vaborbactam (fu 0,9)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,02 / 0,05 / 0,1 | total (liquido) | 0,08 / 0,2 / 0,4 | Meropenem Population Pharmacokinetics and Simulations in Plasma, Cerebrospinal Fluid, and Brain Tissue. Alshaer MH, B… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,34 / 0,5 / 0,62 | total | — | Target Site Pharmacokinetics of Meropenem: Measurement in Human Explanted Lung Tissue by Bronchoalveolar Lavage, Micr… | coerenza e pertinenza |
| Osso | estrapolato | 0,1 / 0,2 / 0,3 | total | — | Antibiotic Penetration Into Bone and Joints: An Updated Review. Thabit AK, Fatani DF, Bamakhrama MS, et al. Internati… | estrapolazione dichiarata |
| Cute / tessuti molli | misurato | 0,5 / 0,72 / 0,72 | total | — | Population Pharmacokinetics and Target Attainment of Meropenem in Plasma and Tissue of Morbidly Obese Patients After … | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,7 / 0,94 / 0,94 | total | — | Population Pharmacokinetics and Target Attainment of Meropenem in Plasma and Tissue of Morbidly Obese Patients After … | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | misurato | 0,05 / 0,1 / 0,15 | total | — | Penetration and Decay of Meropenem Into the Human Aqueous Humor and Vitreous. Schauersberger J, Amon M, Wedrich A, et… | coerenza e pertinenza |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Population PK/PD Modelling of Meropenem in Preterm Newborns Based on Therapeutic Drug Monitoring Data. Zyryanov S, Bo… | coerenza e pertinenza |

### Oxacillin (fu 0,10)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | estrapolato | 0,03 / 0,03 / 0,28 | libero/libero | — | The Passage of Cloxacillin Into Cerebrospinal Fluid in the Absence of Meningitis. Schievink HI, Mattie H, Thomeer … | estrapolazione dichiarata |
| Polmone / ELF | nessun dato | — | — | — | — | nessun dato |
| Osso | misurato | 0,18 / 0,21 / 0,21 | libero/libero | — | Antibiotic Penetration Into Bone and Joints: An Updated Review. Thabit AK, Fatani DF, Bamakhrama MS, et al. Intern… | fonte letta |
| Cute / tessuti molli | nessun dato | — | — | — | Antibiotic Penetration Into Bone and Joints: An Updated Review. Thabit AK, Fatani DF, Bamakhrama MS, et al. Intern… | nessun dato |
| Addome / peritoneo | nessun dato | — | — | — | — | nessun dato |
| Occhio (umor acqueo / vitreo) | estrapolato | — | — | — | Pharmacokinetics of the Penicillins in Man. Barza M, Weinstein L. Clinical Pharmacokinetics. 1976;1(4):297-308 | estrapolazione dichiarata |
| Urine | indice urinario | 5 / 15 / 50 | urinary | — | Pharmacokinetics of the Penicillins in Man. Barza M, Weinstein L. Clinical Pharmacokinetics. 1976;1(4):297-308 | fonte letta |

### Piperacillin + tazobactam (fu 0,7)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,007 / 0,037 / 0,077 | total (liquido) | 0,02 / 0,02 / 0,02 | Population Pharmacokinetics of Piperacillin-Tazobactam in the Plasma and Cerebrospinal Fluid of Critically Ill Patien… | fonte letta (Kumta 2025 per l'adulto, Wang 2026 per il bambino); base libera convertita con fu |
| Polmone / ELF | misurato | 0,31 / 0,5 / 0,61 | total (liquido) | — | Alveolar Concentrations of Piperacillin/Tazobactam Administered in Continuous Infusion to Patients With Ventilator-As… | coerenza e pertinenza |
| Osso | misurato | 0,18 / 0,23 / 0,26 | total | — | Penetration of Piperacillin-Tazobactam Into Cancellous and Cortical Bone Tissues. Incavo SJ, Ronchetti PJ, Choi JH, e… | coerenza e pertinenza |
| Cute / tessuti molli | misurato | 0,6 / 0,85 / 1,1 | total | — | Pharmacokinetics and Tissue Penetration of Tazobactam and Piperacillin in Patients Undergoing Colorectal Surgery. Kin… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,43 / 0,55 / 0,59 | total | 0,7 / 0,7 / 0,7 | Distribution of Piperacillin-Tazobactam Into Cerebrospinal, Peritoneal, and Pleural Fluid in Children Aged 0-18 Years… | fonte letta (Wang 2026); base libera convertita con fu |
| Occhio (umor acqueo / vitreo) | nessun dato | — | — | — | — | nessun dato |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | A Pooled Pharmacokinetic Analysis for Piperacillin/Tazobactam Across Different Patient Populations: From Premature In… | coerenza e pertinenza |

### Posaconazole (fu 0,015)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | caso singolo | 0,05 / 0,1 / 0,22 | total | 0,006 / 0,008 / 0,043 | Cerebrospinal Fluid Concentrations of Posaconazole in Paediatric Leukaemia Patients. Körholz K, Holterhus M, Gordon K… | estrapolazione dichiarata |
| Polmone / ELF | indiretto | 0,84 / 0,84 / 0,84 | total | — | Posaconazole: A Broad-Spectrum Triazole Antifungal. Torres HA, Hachem RY, Chemaly RF, Kontoyiannis DP, Raad II. The L… | estrapolazione dichiarata |
| Osso | nessun dato | — | — | — | — | nessun dato |
| Cute / tessuti molli | nessun dato | — | — | — | — | nessun dato |
| Addome / peritoneo | nessun dato | — | — | — | — | nessun dato |
| Occhio (umor acqueo / vitreo) | nessun dato | — | — | — | — | nessun dato |
| Urine | indice urinario | 0,5 / 1,5 / 5 | urinary | — | Population Pharmacokinetics of Total and Unbound Concentrations of Intravenous Posaconazole in Adult Critically Ill P… | coerenza e pertinenza |

### Teicoplanin (fu 0,1)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,01 / 0,05 / 0,1 | total | — | Clinical Pharmacokinetics of Teicoplanin. Rowland M. Clinical Pharmacokinetics. 1990;18(3):184-209. doi:10.2165/00003… | coerenza e pertinenza |
| Polmone / ELF | umano debole | 0,2 / 0,3 / 0,5 | total | — | Clinical Pharmacokinetics of Teicoplanin. Rowland M. Clinical Pharmacokinetics. 1990;18(3):184-209. doi:10.2165/00003… | estrapolazione dichiarata |
| Osso | misurato | 0,1 / 0,12 / 0,15 | total | — | Clinical Pharmacokinetics of Teicoplanin. Wilson AP. Clinical Pharmacokinetics. 2000;39(3):167-83. doi:10.2165/000030… | coerenza e pertinenza |
| Cute / tessuti molli | misurato | 0,5 / 0,77 / 0,77 | total | — | Clinical Pharmacokinetics of Teicoplanin. Rowland M. Clinical Pharmacokinetics. 1990;18(3):184-209. doi:10.2165/00003… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,4 / 0,7 / 0,95 | total | — | Teicoplanin, Its Pharmacokinetics, Blister and Peritoneal Fluid Penetration. Wise R, Donovan IA, McNulty CA, Waldron … | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | misurato | 0,02 / 0,05 / 0,1 | total | — | Clinical Pharmacokinetics of Teicoplanin. Wilson AP. Clinical Pharmacokinetics. 2000;39(3):167-83. doi:10.2165/000030… | coerenza e pertinenza |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Clinical Pharmacokinetics of Teicoplanin. Rowland M. Clinical Pharmacokinetics. 1990;18(3):184-209. doi:10.2165/00003… | coerenza e pertinenza |

### Tobramycin (fu 0,9)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | estrapolato | 0,05 / 0,1 / 0,3 | total | — | Pacifici GM. Clinical Pharmacology of Tobramycin. Clin Res Stud. 2023. | estrapolazione dichiarata |
| Polmone / ELF | misurato | 0,3 / 0,51 / 1,53 | total | — | Tobramycin Penetration Into Epithelial Lining Fluid of Patients With Pneumonia. Carcas AJ, García-Satué JL, Zapater P… | coerenza e pertinenza |
| Osso | estrapolato | 0,2 / 0,3 / 0,4 | total | — | Pharmacokinetics and Pharmacodynamics of Antibiotics in Bone. Cornelia B. Landersdorfer, Jürgen B. Bulitta, Roger L. … | estrapolazione dichiarata |
| Cute / tessuti molli | misurato | 1 / 1,35 / 1,35 | total | — | Gentamicin and Tobramycin Penetration Into Synovial Fluid. Dee TH, Kozin F. Antimicrobial Agents and Chemotherapy. 19… | coerenza e pertinenza |
| Addome / peritoneo | umano debole | 0,3 / 0,5 / 0,75 | total | — | Penetration of Tobramycin Into Infected Extravascular Fluids and Its Therapeutic Effectiveness. Hall WH, Gerding DN, … | estrapolazione dichiarata |
| Occhio (umor acqueo / vitreo) | umano debole | 0,02 / 0,05 / 0,1 | total | — | Tobramycin Levels in Human Eyes. Furgiuele FP, Smith JP, Baron JG. American Journal of Ophthalmology. 1978;85(1):121-… | estrapolazione dichiarata |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Tobramycin Sulfate Elimination in Premature Infants. Arbeter AM, Saccar CL, Eisner S, Sarni E, Yaffe SJ. The Journal … | coerenza e pertinenza |

### Vancomycin (fu 0,45)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,02 / 0,29 / 0,62 | total | — | Population Pharmacokinetics of Vancomycin in Serum and Cerebrospinal Fluid: Variability in Cerebrospinal Fluid Concen… | coerenza e pertinenza |
| Polmone / ELF | misurato | 0,15 / 0,48 / 0,84 | total | — | Analysis of Vancomycin Entry Into Pulmonary Lining Fluid by Bronchoalveolar Lavage in Critically Ill Patients. Lamer … | coerenza e pertinenza |
| Osso | misurato | 0,2 / 0,41 / 0,89 | total | — | Penetration of Vancomycin Into Noninfected Bone in Patients Undergoing Total Joint Arthroplasty Evaluated by a Minima… | coerenza e pertinenza |
| Cute / tessuti molli | nessun dato | — | — | — | Plasma and Interstitial Fluid Population Pharmacokinetics of Vancomycin in Critically Ill Patients With Sepsis. Abrah… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,18 / 0,5 / 0,66 | total | — | Vancomycin Penetration Into Intra-Abdominal Compartments: Site Concentration Disparities and Implications for Dose Op… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | misurato | 0,02 / 0,05 / 0,08 | total | — | Vancomycin Levels in Human Aqueous Humour After Intravenous and Subconjunctival Administration. Souli M, Kopsinis G, … | coerenza e pertinenza |
| Urine | indice urinario | 10 / 30 / 100 | urinary | — | Towards Rational Dosing Algorithms for Vancomycin in Neonates and Infants Based on Population Pharmacokinetic Modelin… | coerenza e pertinenza |

### Voriconazole (fu 0,42)

| Sede | Qualità | Kp min / typ / max | Base | Kp pediatrico | Riferimento principale | Esito |
| --- | --- | --- | --- | --- | --- | --- |
| SNC / liquor | misurato | 0,4 / 0,5 / 1 | total | 0,35 / 0,57 / 1,36 | A Reference Laboratory Experience of Clinically Achievable Voriconazole, Posaconazole, and Itraconazole Concentration… | coerenza e pertinenza |
| Polmone / ELF | misurato | 7,1 / 7,1 / 7,1 | total | — | Human Tissue Distribution of Voriconazole. Weiler S, Fiegl D, MacFarland R, et al. Antimicrobial Agents and Chemother… | coerenza e pertinenza |
| Osso | estrapolato | 0,3 / 0,5 / 1 | total | — | Human Tissue Distribution of Voriconazole. Weiler S, Fiegl D, MacFarland R, et al. Antimicrobial Agents and Chemother… | estrapolazione dichiarata |
| Cute / tessuti molli | misurato | 0,35 / 1 / 1 | libero/libero | — | Microdialysis of Voriconazole and Its N-Oxide Metabolite: Amalgamating Knowledge of Distribution and Metabolism Proce… | coerenza e pertinenza |
| Addome / peritoneo | misurato | 0,54 / 0,6 / 0,94 | total | — | Pharmacokinetics of Voriconazole in Peritoneal Fluid of Critically Ill Patients. Lin XB, Hu XG, Tang ZX, et al. Antim… | coerenza e pertinenza |
| Occhio (umor acqueo / vitreo) | misurato | 0,4 / 0,5 / 0,7 | total | — | Voriconazole Concentration in Human Aqueous Humor and Plasma During Topical or Combined Topical and Systemic Administ… | coerenza e pertinenza |
| Urine | indice urinario | 0,5 / 1,5 / 5 | urinary | — | Pharmacokinetic/Pharmacodynamic Profile of Voriconazole. Theuretzbacher U, Ihle F, Derendorf H. Clinical Pharmacokine… | coerenza e pertinenza |

Totale: 231 voci.

### Scelte e aggiustamenti

1. **Base dei rapporti.** I Kp sono totale/totale, tranne gli indici urinari, la ciprofloxacina nel
   polmone (vedi sotto) e le tre molecole a legame saturabile, che sono libero/libero. Le voci la
   cui fonte misura concentrazioni
   libere sono convertite con la frazione libera: ceftolozano polmone (ELF/plasma libero
   0,50-0,62 × fu 0,82) e cute (ISF libero 0,75-0,92 × fu 0,82), linezolid cute (ISF libero
   1,3-1,4 × fu 0,69), piperacillina-tazobactam nel bambino (Wang 2026: liquor 0,02 e
   peritoneale 1,00 sul libero, cioè 0,014 e 0,70 sul totale). I rapporti 0,07 e 1,48 dello
   stesso articolo sono del tazobactam e non della piperacillina.
2. **Ceftolozano-tazobactam, addome.** Yoshimura 2023 (*Infect Dis Ther* 12(1):193-207,
   doi:10.1007/s40121-022-00720-x): liquido peritoneale/plasma 0,74 dopo la prima dose e 1,15
   dopo due. Il valore tipico è 1,15, più vicino allo stato stazionario del TDM.
3. **Ceftarolina, ceftobiprolo e ceftolozano, osso.** Nessuno studio di penetrazione ossea umana su
   PubMed ed Europe PMC; Gatti 2022 (PMC8944676) scrive che per i primi due la questione resta
   aperta. Il valore 0,10 / 0,15 / 0,30 è un'estrapolazione di classe dai rapporti misurati
   nell'uomo (ceftriaxone 0,09-0,24, ceftazidima 0,03-0,08, cefepime 0,87-1,06, piperacillina
   0,18-0,23).
4. **Urine.** Il valore è un indice urinario (concentrazione urinaria su plasmatica), non un
   rapporto tissutale.
5. **Cefazolina e oxacillina, liquor.** Il valore tipico è quello a barriera integra: cefazolina
   0,18 dal rapporto senza meningite e con meningite di Le Turnier 2020, oxacillina 0,03 dal 3%
   del libero plasmatico che Schievink 1993 misura a meningi non infiammate. Nella meningite
   stafilococcica l'oxacillina salirebbe a 0,18. Il referto decide sul rapporto più basso fra
   plasma e sito, quindi il valore basso spinge ad aumentare la dose: è la direzione prudente
   nella meningite, dove la cloxacillina è stata sospesa per fallimento in 2 pazienti su 9.
6. **Oxacillina, liquor e target.** Le due fonti liquorali misurano cloxacillina, non oxacillina:
   è un'analogia di classe dichiarata, la stessa che il referto usa già per il target di
   Guilhaumou 2019.
7. **Rapporti su omogenato di tessuto.** Osso di cefazolina, ceftriaxone e oxacillina e grasso
   epiploico del ceftriaxone sono rapporti fra concentrazione nell'omogenato e plasma totale, usati
   come libero/libero senza conversione. L'omogenato comprende il liquido interstiziale, quindi
   questa scelta sottostima il farmaco libero al sito: lo scarto va nella direzione prudente ed è
   scritto nel campo `conv` di ogni voce.

### Punti aperti e valori assunti

- **Ciprofloxacina, polmone**: intervallo 1,0-4,0 costruito su basi diverse (secrezioni
  bronchiali 1,16 sul totale contro ELF circa 4,0 sul plasma libero, cioè circa 2,8 sul totale).
  Tenuto largo perché la scelta di una sola delle due misure cambierebbe il valore tipico.
- **Ceftarolina, ceftobiprolo e ceftolozano, osso**: 0,10 / 0,15 / 0,30 è assunto per
  estrapolazione di classe, dichiarata nella voce.
- **Pacifici**, *Clin Res Stud* 2023: unico riferimento non trovato in nessuna banca dati, la
  rivista non è indicizzata. La voce che lo cita è comunque una estrapolazione di classe
  dichiarata, quindi il riferimento non regge un valore misurato.
- **Ceftriaxone, occhio**: 0,05 / 0,10 / 0,15 nasce dall'umor acqueo misurato (0,93 mg/L a 2 h
  dopo 1 g, Axelrod 1985) diviso per una concentrazione sierica libera assunta di 8-10 mg/L, perché
  lo studio non dà la sierica appaiata. È l'unica delle 21 voci nuove con un valore in parte
  assunto, ed è marcata *umano debole*.
- **Ceftriaxone, polmone**: nessun rapporto ELF/plasma è pubblicato nell'uomo. Le simulazioni
  dell'esposizione polmonare assumono la penetrazione completa del farmaco libero come caso
  migliore (MacVane 2014, *AAC* 58(12):7520-6). La voce dichiara l'assenza del dato e nella
  polmonite il referto decide sul rapporto plasmatico.
- **Ceftriaxone, cute**: nessuno studio di microdialisi o di bolla cutanea. Finazzi 2022
  (*Antibiotics* 11(9):1164) attribuisce al ceftriaxone un rapporto muscolo/plasma libero di
  0,23-0,24 citando Connors 1990, che misura cefazolina e cefuroxima: il valore non è usato.
- **Frazione libera del ceftriaxone**: a plasma totale 63,55 mg/L l'equazione di legame del
  referto dà 0,064, mentre Grégoire 2019 misura 0,076 sugli stessi pazienti adulti. Scarto del
  16%, nella direzione prudente.
- **Cefiderocol**: è l'unica molecola già nel dataset la cui regola porta una frazione libera
  abbastanza bassa (0,42) da far divergere le due basi oltre il fattore 2. Le altre con un `fu`
  (meropenem-vaborbactam 0,98, ceftazidima-avibactam 0,90, ceftobiprolo 0,84, ceftolozano 0,80,
  fosfomicina 1,0) stanno entro il 25%. Le sue voci restano su base totale.
- Le 197 voci non lette sulla fonte restano da verificare una per una se serve una garanzia più
  forte della coerenza interna.

## Prove

`python -m pytest tests` legge i due file di dati e controlla la struttura delle voci.

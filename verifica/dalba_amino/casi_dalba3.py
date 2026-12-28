"""
Verifica del modello Mariani a 3 compartimenti (dalbavancina): casi e risultati PIGATO.
Stessi 12 casi clinici di casi_dalba_amino.py, con il modello finale del 26/11/2026 al posto
del v1 a 2 compartimenti. Uso: python casi_dalba3.py <repo> <cartella_uscita>
"""
import sys, json, csv
import numpy as np

sys.path.insert(0, sys.argv[1])
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parent))
from pigato_bayes import models
from pigato_bayes.pk_engine import conc, mappa_bayesiana, tempo_sotto_soglia
from casi_dalba_amino import DALBA, SOGLIA, G, metriche_app

PAR = ('CL', 'V1', 'Q', 'V2', 'Q3', 'V3')
MA = list(models.DALBA_MODELLI)[0]
out = []
for id, descr, mod, peso, storia, livelli in DALBA:
    if mod != MA:
        continue                      # Cojutti e Baiardi restano a 2 compartimenti
    pr = models.prior_dalba(peso, MA)
    t_inf = pr['t_inf']
    om = dict(pr['omega'])
    par, _ = mappa_bayesiana(pr['par'], om, storia, livelli, pr['sigma_prop'], 0.0, t_inf,
                             errore=pr['errore'])
    par_lib, _ = mappa_bayesiana(pr['par'], om, storia, livelli, pr['sigma_prop'], 0.0, t_inf,
                                 limiti=(1e-6, 1e6), errore=pr['errore'])
    stimati = [k for k in PAR if om.get(k, 0) > 0]
    lim = [k for k in stimati if not (0.0501 < par[k] / pr['par'][k] < 9.99)]
    usa = par_lib if lim else par
    m = metriche_app(usa, storia, t_inf)
    t_val = max(livelli[-1]['ore'], storia[-1]['ore'])
    tgrid = np.round(np.linspace(0, storia[-1]['ore'] + 40 * G, 97), 4).tolist()
    out.append(dict(id=id.replace('B', 'M3_'), descr=descr.replace('Mariani', 'Mariani 3 cmt'),
                    cov=dict(peso=peso), modello=pr['nome'], prior=pr['par'], omega=om,
                    stimati=stimati, sigma_prop=pr['sigma_prop'], sigma_add=0.0, errore=pr['errore'], t_inf=t_inf,
                    storia=storia, livelli=livelli, map=par, map_senza_limiti=par_lib,
                    limiti_attivi=lim, auc24=m['auc24'], cmin=m['cmin'],
                    finestra=dict(start=m['w_start'], len=m['w_len'], fattore=m['fattore'], dosi=m['dosi']),
                    tgrid=tgrid, pop_curve=conc(pr['par'], storia, tgrid, t_inf).tolist(),
                    soglia=SOGLIA, t_val=t_val,
                    t_sotto_soglia=tempo_sotto_soglia(usa, storia, SOGLIA, t_val, t_val + 2400,
                                                      passo=2.0, t_inf=t_inf)))
json.dump(out, open(f'{sys.argv[2]}/casi_dalba3.json', 'w'), indent=1, ensure_ascii=False)
with open(f'{sys.argv[2]}/pigato_dalba3.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['id', 'stimati'] + list(PAR) + ['AUC24', 'Cmin', 't_sotto_soglia_h', 'limiti_attivi'])
    for r in out:
        p = r['map_senza_limiti'] if r['limiti_attivi'] else r['map']
        w.writerow([r['id'], ';'.join(r['stimati'])] + [p[k] for k in PAR]
                   + [r['auc24'], r['cmin'], r['t_sotto_soglia'], ';'.join(r['limiti_attivi'])])
print(len(out), 'casi;', 'limiti attivi:', [r['id'] for r in out if r['limiti_attivi']])

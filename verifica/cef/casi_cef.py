"""
Verifica PIGATO TDM, ceftriaxone: casi e risultati PIGATO.
Riproduce _calcola di bayes_page (omega pubblicati).
L'eGFR entra come covariata già calcolata (le formule renali si verificano a parte); con
altezza e creatinina il prior lo ricalcola da sé con l'equazione di Schwartz 2012, che è quella
del modello di Hartman.
Uso: python casi_cef.py <repo> <cartella_uscita>
"""
import sys, json, csv
import numpy as np

sys.path.insert(0, sys.argv[1])
from pigato_bayes import models
from pigato_bayes.pk_engine import conc, mappa_bayesiana, metriche_finestra

OUT = sys.argv[2]


def regime(n, tau, dose, tinf=0.5, t0=0.0):
    return [{'ore': t0 + i * tau, 'dose': dose, 'tinf': tinf} for i in range(n)]


C = []
def caso(id, descr, sesso, gg, peso, storia, livelli, egfr=None, crea=None, altezza=None,
         crrt=False, Sc=0.2, Qef=2.0):
    C.append(dict(id=id, descr=descr, sesso=sesso, gg=gg, peso=peso, egfr=egfr, crea=crea,
                  altezza=altezza, crrt=crrt, Sc=Sc, Qef=Qef, storia=storia, livelli=livelli))


# --- paziente tipo e dintorni: eGFR dato come covariata, senza altezza né creatinina
caso('F01', 'Paziente tipo di Hartman, 2,5 anni 14 kg, eGFR 85,22, 100 mg/kg/die, picco + valle',
     'Maschio', 924, 14.0, regime(3, 24, 1400), [{'ore': 49.0, 'conc': 210.0}, {'ore': 71.5, 'conc': 35.0}],
     egfr=85.22)
caso('F02', 'Lattante 4 mesi 5,5 kg, eGFR 60, 100 mg/kg/die, una valle',
     'Femmina', 120, 5.5, regime(3, 24, 550), [{'ore': 71.5, 'conc': 25.0}], egfr=60)
caso('F03', 'Adolescente 15 anni 50 kg, eGFR 120, 2 g/die, una valle',
     'Maschio', 5479, 50.0, regime(3, 24, 2000), [{'ore': 71.5, 'conc': 28.0}], egfr=120)
caso('F04', 'Insufficienza renale, eGFR 20, 6 anni 20 kg, valle alta',
     'Femmina', 2191, 20.0, regime(3, 24, 2000), [{'ore': 71.5, 'conc': 180.0}], egfr=20)
caso('F05', 'Clearance renale aumentata, eGFR 180, 3 anni 15 kg (estrapolazione dichiarata)',
     'Maschio', 1096, 15.0, regime(4, 24, 1500), [{'ore': 95.5, 'conc': 12.0}], egfr=180)
caso('F06', '50 mg/kg × 2, 8 anni 26 kg, eGFR 100, picco + valle',
     'Femmina', 2922, 26.0, regime(6, 12, 1300), [{'ore': 61.0, 'conc': 190.0}, {'ore': 71.8, 'conc': 60.0}],
     egfr=100)
caso('F07', 'eGFR mancante: usato il riferimento 85,22 del modello',
     'Maschio', 1500, 13.0, regime(3, 24, 1300), [{'ore': 71.5, 'conc': 40.0}])
caso('F08', 'CRRT (Sc 0,2 × Qef 2,0), 10 anni 32 kg, eGFR 15',
     'Femmina', 3652, 32.0, regime(3, 24, 2000), [{'ore': 49.0, 'conc': 230.0}, {'ore': 71.5, 'conc': 90.0}],
     egfr=15, crrt=True, Sc=0.2, Qef=2.0)
# --- eGFR ricalcolato dal prior con Schwartz 2012 (altezza + creatinina)
caso('F09', 'eGFR da altezza e creatinina (Schwartz 2012), 2,5 anni 14 kg 93 cm crea 0,40',
     'Maschio', 924, 14.0, regime(3, 24, 1400), [{'ore': 49.0, 'conc': 205.0}, {'ore': 71.5, 'conc': 33.0}],
     crea=0.40, altezza=93.0)
caso('F10', 'eGFR da altezza e creatinina, adolescente 16 anni 55 kg 168 cm crea 0,85',
     'Femmina', 5844, 55.0, regime(3, 24, 2000), [{'ore': 71.5, 'conc': 30.0}], crea=0.85, altezza=168.0)
# --- casi limite del motore e della stima
caso('F11', 'Regime irregolare, infusioni 0,5/1/0,5 h, tre livelli',
     'Maschio', 2000, 18.0, [{'ore': 0.0, 'dose': 1800, 'tinf': 0.5}, {'ore': 22.0, 'dose': 1800, 'tinf': 1.0},
                             {'ore': 47.0, 'dose': 900, 'tinf': 0.5}],
     [{'ore': 23.0, 'conc': 45.0}, {'ore': 47.5, 'conc': 120.0}, {'ore': 70.0, 'conc': 18.0}], egfr=95)
caso('F12', 'Campionamento ricco, sette livelli, 5 anni 18 kg',
     'Femmina', 1826, 18.0, regime(2, 24, 1800),
     [{'ore': 24.6, 'conc': 260.0}, {'ore': 25.5, 'conc': 200.0}, {'ore': 27.0, 'conc': 160.0},
      {'ore': 30.0, 'conc': 120.0}, {'ore': 36.0, 'conc': 75.0}, {'ore': 42.0, 'conc': 50.0},
      {'ore': 47.8, 'conc': 33.0}], egfr=90)
caso('F13', 'Valle molto bassa (2 mg/L): la libera sta sotto 4 × MIC',
     'Maschio', 3000, 24.0, regime(3, 24, 1200), [{'ore': 71.5, 'conc': 2.0}], egfr=150)
caso('F14', 'Valle molto alta (262 mg/L, il massimo della coorte EXPAT Kids): sopra la soglia dei 100',
     'Femmina', 400, 8.0, regime(3, 24, 800), [{'ore': 71.5, 'conc': 262.0}], egfr=25)
caso('F15', 'Dose singola, un solo livello',
     'Maschio', 1200, 11.0, regime(1, 24, 1100), [{'ore': 23.5, 'conc': 38.0}], egfr=88)
caso('F16', 'Fuori popolazione: 20 anni 70 kg',
     'Maschio', 7305, 70.0, regime(3, 24, 2000), [{'ore': 71.5, 'conc': 22.0}], egfr=100)


def metriche_app(par, storia, t_inf):
    """Come bayes_page._calcola."""
    t_last = storia[-1]['ore']
    taus = np.diff([s['ore'] for s in storia])
    tau_med = float(np.median(taus)) if len(taus) else None
    proiez = list(storia)
    if tau_med and tau_med < 24:
        k = 1
        while t_last + k * tau_med < t_last + 24 - 1e-6:
            proiez.append({'ore': t_last + k * tau_med, 'dose': storia[-1]['dose'], 'tinf': storia[-1]['tinf']})
            k += 1
    if tau_med and tau_med > 24:
        auc, cmax, cmin = metriche_finestra(par, storia, t_last, tau_med, t_inf)
        return dict(auc24=auc * 24 / tau_med, cmin=cmin, w_start=t_last, w_len=tau_med, dosi=storia,
                    fattore=24 / tau_med)
    auc, cmax, cmin = metriche_finestra(par, proiez, t_last, 24.0, t_inf)
    if len(proiez) == 1:
        cmin = float(conc(par, proiez, t_last + 24.0, t_inf)[0])
    return dict(auc24=auc, cmin=cmin, w_start=t_last, w_len=24.0, dosi=proiez, fattore=1.0)


PAR = ('CL', 'V1', 'Q', 'V2')
out = []
for c in C:
    pr = models.prior_ceftriaxone(c['sesso'], c['gg'], c['peso'], c['altezza'], c['crea'],
                                  c['crrt'], c['Sc'], c['Qef'], egfr=c['egfr'])
    t_inf = pr['t_inf']
    storia = [{**s, 'tinf': s['tinf'] if s['tinf'] > 0 else t_inf} for s in c['storia']]
    om = dict(pr['omega'])
    err = pr.get('errore', 'log')
    par, descr = mappa_bayesiana(pr['par'], om, storia, c['livelli'], pr['sigma_prop'], pr['sigma_add'],
                                 t_inf, errore=err)
    par_lib, _ = mappa_bayesiana(pr['par'], om, storia, c['livelli'], pr['sigma_prop'], pr['sigma_add'],
                                 t_inf, limiti=(1e-6, 1e6), errore=err)
    stimati = [k for k in PAR if om.get(k, 0) > 0]
    lim = [k for k in stimati if not (0.0501 < par[k] / pr['par'][k] < 9.99)]
    usa = par_lib if lim else par
    m = metriche_app(usa, storia, t_inf)
    tgrid = np.round(np.linspace(0, storia[-1]['ore'] + 24, 97), 4).tolist()
    cov = {k: c.get(k) for k in ('sesso', 'gg', 'peso', 'crea', 'egfr', 'altezza', 'crrt', 'Sc', 'Qef')}
    out.append(dict(id=c['id'], cov=cov, descr=c['descr'], modello=pr['nome'], fuori_range=pr['fuori_range'],
                    note=pr['note'], prior=pr['par'], omega_pubblicati=pr['omega'], omega=om, stimati=stimati,
                    sigma_prop=pr['sigma_prop'], sigma_add=pr['sigma_add'], errore=err, t_inf=t_inf,
                    storia=storia, livelli=c['livelli'], map=par, map_senza_limiti=par_lib, limiti_attivi=lim,
                    auc24=m['auc24'], cmin=m['cmin'],
                    finestra=dict(start=m['w_start'], len=m['w_len'], fattore=m['fattore'], dosi=m['dosi']),
                    tgrid=tgrid, pop_curve=conc(pr['par'], storia, tgrid, t_inf).tolist()))

json.dump(out, open(f'{OUT}/casi_cef.json', 'w'), indent=1, ensure_ascii=False)
with open(f'{OUT}/pigato_cef.csv', 'w', newline='') as f:
    w = csv.writer(f)
    w.writerow(['id', 'stimati', 'CL', 'V1', 'Q', 'V2', 'AUC24', 'Cmin', 'limiti_attivi'])
    for r in out:
        p = r['map_senza_limiti'] if r['limiti_attivi'] else r['map']
        w.writerow([r['id'], '+'.join(r['stimati']), f"{p['CL']:.6f}", f"{p['V1']:.6f}",
                    f"{p['Q']:.6f}", f"{p['V2']:.6f}", f"{r['auc24']:.6f}", f"{r['cmin']:.6f}",
                    '+'.join(r['limiti_attivi'])])
print(f"{len(out)} casi scritti in {OUT}/casi_cef.json e {OUT}/pigato_cef.csv")

"""
Modelli di popolazione (prior) per la TDM bayesiana.

Ogni funzione prior_* restituisce un dict:
  par:    valori tipici {'CL','V1','Q','V2'} in L/h e L (Q=V2=0 → 1 cmt;
          'Q3','V3' in più per i modelli a 3 compartimenti)
  omega:  SD su scala log per parametro (0 = fisso)
  sigma_prop, sigma_add: errore residuo
  t_inf:  durata infusione predefinita (h)
  nome:   riferimento bibliografico del modello applicato
  note:   lista di avvertenze da mostrare
  fuori_range: True se il paziente è fuori dalla popolazione del modello

Stato della verifica sulle fonti (26/10/2026): vedi VERIFICA in fondo al file.
"""

from .pk_engine import emivite, omega_da_cv, volume_stazionario
from . import renal

# ============================================================
# DAPTOMICINA
# ============================================================

# Soraluce 2018, Tabella 3 (modello finale): CL = CLNR + θ·(Clcr/49) [+ CLEC],
# CLNR 0,160 L/h, θ 0,367 L/h, V 12,30 L, IIV CL 36,7% e V 27,8%. Clcr con Cockcroft-Gault.
# Errore residuo: "RE additive (log-scale)" 0,123, cioè additivo su ln(C), equivalente al
# log-normale in scala naturale. Il valore è una varianza, non una SD: gli autori non lo
# dichiarano, ma si ricava dalla Figura 1 del paper (verifica del 28/12/2026), dove il
# rapporto fra il residuo di ln(C) nel pannello b e l'IWRES nel pannello d vale 0,351
# (mediana su 11 punti isolati, campo 0,336-0,362); sui 35 punti misurabili la SD 0,351 ne
# riconcilia 30, la SD 0,123 nessuno, perché servirebbero IWRES fino a 9, fuori dall'asse.
# Con 0,123 usato come SD le concentrazioni misurate pesavano circa 8 volte il dovuto.
SORALUCE = {'CLNR': 0.160, 'CLR_theta': 0.367, 'Clcr_ref': 49.0, 'V': 12.30,
            'omega_CL': omega_da_cv(36.7), 'omega_V': omega_da_cv(27.8),
            'sigma_var': 0.123, 'sigma': 0.123 ** 0.5}

# Lattanti sotto i 4 mesi — Cohen-Wolkowiez M, et al. Pediatr Infect Dis J 2012;31(9):935-937
# (PMC3421038): 20 lattanti sotto i 120 giorni, età gestazionale 23–40 settimane, peso 0,60–3,98 kg,
# dose singola 6 mg/kg in 60 min, 85 concentrazioni, analisi non compartimentale (WinNonlin).
# Mediana (intervallo): CL 0,021 L/h/kg (0,016–0,034), V 0,21 L/kg (0,11–0,34), t1/2 6,2 h.
# Gli autori non trovano alcuna relazione fra CL o V ed età gestazionale, postnatale,
# postmestruale o creatinina; erano esclusi i lattanti con creatinina sopra 1,0 mg/dL.
# Gli omega sono ricavati dall'intervallo: SD su scala log = ln(max/min)/d_20, con d_20 = 3,735
# (ampiezza media del campo di variazione per n = 20), cioè CV 20% su CL e 30% su V.
NEONATI = {'CL': 21.0, 'V': 0.21, 'omega_CL': 0.203, 'omega_V': 0.302, 'gg_max': 120}

# CL in mL/h/kg, SD in mL/h/kg, V in L/kg. Wei 2020 non è un modello di popolazione: ne
# riprende i dati, e le sue CL coincidono riga per riga con le due fonti primarie, lette sui
# PDF il 28/12/2026. Il volume è il Vss di quelle fonti (prima 0,17 e 0,11 L/kg, assunti):
#   3–24 mesi  Bradley JS, et al. Pediatr Infect Dis J 2014;33:936-939, Tabella 1,
#              media (CV%): Vss 127,7 (9,2) / 134,9 (21,2) / 121,7 (25,2) mL/kg;
#   2–17 anni  Abdel-Rahman SM, et al. Pediatr Infect Dis J 2008;27:330-334, Tabella 2,
#              media ± SD: Vss 0,13 ± 0,02 / 0,12 ± 0,02 / 0,11 ± 0,02 L/kg.
# Nessuna delle due pubblica il volume centrale, quindi il Vss viene usato in un solo
# compartimento: l'AUC non cambia (dipende solo dalla CL) ma l'emivita risulta più corta
# della pubblicata sotto i 12 anni (4,5 contro 5,1 h a 3–6 mesi, 4,9 contro 5,6 a 7–11
# anni), e la valle può essere sottostimata. L'omega del volume resta 0,25 assunto: le
# dispersioni qui sopra vengono da gruppi di 5–8 bambini con dose singola e includono
# l'errore di stima, quindi sottostimano la variabilità di popolazione.
WEI = {
    '3-6m':   {'CL': 19.7, 'SD': 5.5, 'V': 0.1277},
    '7-12m':  {'CL': 19.6, 'SD': 5.8, 'V': 0.1349},
    '13-24m': {'CL': 21.8, 'SD': 3.0, 'V': 0.1217},
    '2-6y':   {'CL': 20.0, 'SD': 6.1, 'V': 0.13},
    '7-11y':  {'CL': 17.0, 'SD': 5.7, 'V': 0.12},
    '12-17y': {'CL': 11.0, 'SD': 2.1, 'V': 0.11},
}
# Correzione per la funzione renale (28/12/2026, scelta di Marcello): relazione continua di
# Dvorchik B, et al. Antimicrob Agents Chemother 2004;48:2799-2807 (popPK su 282 soggetti,
# Tabella 3): CL = 0,807 + 0,0514·(CrCl − 91,2)/10 L/h nel maschio a 37,2 °C, 0,269 L/h in
# dialisi. Estrapolata a CrCl 0 dà 0,338 L/h, cioè una quota non renale del 42% (escrezione
# urinaria immodificata 50–55%). Si applica come fattore moltiplicativo alla CL pediatrica
# di Wei, come già si fa per la ciprofloxacina con la quota renale di Forrest:
#   f(eGFR) = CL(eGFR)/CL(atteso per l'età), limitato a 1
#   dialisi: f = 0,269/CL(atteso)
# Il riferimento è l'eGFR fisiologico dell'età (Rhodin 2009, renal.egfr_atteso_eta), non un
# valore fisso: i modelli pediatrici sono costruiti su bambini con funzione renale normale per
# la loro età, e nel lattante quella è fisiologicamente bassa (28 mL/min/1,73 m² a termine,
# 71 a 6 mesi, 93 a 1 anno). Con un riferimento fisso di 100 la correzione taglierebbe la
# clearance dei lattanti anche con creatinina normale.
# Prima si usavano i rapporti di AUC della Tabella 4 di Ye L, et al. Front Pharmacol
# 2022;13:838599, che nelle fasce moderata, grave ed ESRD vengono da simulazioni a q48h:
# a parità di clearance l'AUC24 a q48h è più bassa, quindi quei rapporti sottostimavano la
# riduzione di clearance dal 10 al 24%. Di Ye resta valida la Tabella 6 (regimi consigliati:
# stessi mg/kg a q48h, dose ridotta solo in ESRD sotto i 7 anni).
DVORCHIK = {'CL_mediana': 0.807, 'crcl_mediana': 91.2, 'pendenza_10': 0.0514,
            'CL_dialisi': 0.269}
# Tetto di eGFR oltre il quale la fascia dichiarata a mano prevale sul valore calcolato
IRC_TETTO = {'Lieve (GFR 60-90)': 90.0, 'Moderata (GFR 30-60)': 60.0,
             'Grave (GFR 15-30)': 30.0, 'ESRD (GFR <15)': 15.0}
# Lim 2021, Tabella 3: l'errore residuo del plasma è dichiarato "Proportional error,
# plasma, %" 8,5% (RSE 28,92%), quindi proporzionale su scala lineare; sul dializzato/urine
# 11% e, in dialisi peritoneale, additivo 0,78 mg. L'IIV è esponenziale. Il paper dichiara
# "No covariates were tested in the pharmacokinetics model": i 40 kg sono il peso secco medio
# delle simulazioni Monte Carlo, non un peso di riferimento del modello, e la scalatura
# lineare sul peso resta un'assunzione di PIGATO.
LIM = {'Vss': 5.90, 'CLren': 0.0226, 'CLnr': 0.158, 'CL_HD': 0.619,
       'omega_V1': 0.112, 'omega_knr': 0.0878, 'sigma': 0.085, 'peso_ref': 40.0}
PD_DAPTO = {'AUC_MIC_staph': 666, 'AUC_MIC_entero': 143, 'Cmin_tox': 24.3}

IRC_OPZIONI = ["Nessuna", "Lieve (GFR 60-90)", "Moderata (GFR 30-60)",
               "Grave (GFR 15-30)", "ESRD (GFR <15)"]



def _banda_wei(gg):
    if gg < 213:
        return '3-6m'
    if gg < 365:
        return '7-12m'
    if gg < 730:
        return '13-24m'
    if gg < 2190:
        return '2-6y'
    if gg < 4380:
        return '7-11y'
    return '12-17y'


def _cl_dvorchik(crcl):
    """CL della daptomicina nell'adulto (L/h) in funzione della clearance della creatinina."""
    d = DVORCHIK
    return max(d['CL_mediana'] + d['pendenza_10'] * (crcl - d['crcl_mediana']) / 10.0, 0.0)


def fattore_renale_dapto(egfr, egfr_atteso=100.0, dialisi=False):
    """Fattore moltiplicativo sulla CL della daptomicina (Dvorchik 2004), <= 1.

    Rapporto fra la CL dell'adulto all'eGFR del paziente e quella all'eGFR fisiologico della
    sua età: una funzione renale normale per l'età non riduce nulla, e la quota non renale
    resta anche a filtrato nullo.
    """
    rif = _cl_dvorchik(egfr_atteso)
    if dialisi:
        return min(1.0, DVORCHIK['CL_dialisi'] / rif)
    return min(1.0, _cl_dvorchik(max(egfr, 0.0)) / rif)


def prior_dapto(sesso, gg, peso, crea, crrt, Sc, Qef, dialisi, egfr=None, altezza=None,
                eg_sett=None, **_):
    eta = gg / 365.25
    note = []
    fuori = False
    if 4380 <= gg < 6570 and dialisi in ("Emodialisi (HD)", "Dialisi Peritoneale (CCPD)"):
        sc = peso / LIM['peso_ref']
        CL = (LIM['CLren'] + LIM['CLnr']) * sc
        V = LIM['Vss'] * sc
        om = {'CL': LIM['omega_knr'], 'V1': LIM['omega_V1']}
        nome = 'Lim SY, et al. J Pediatr Pharmacol Ther 2021;26(2):123-132 [adolescente HD/CCPD]'
        note.append("Valori assoluti di Lim scalati linearmente sul peso (riferimento 40 kg, "
                    "assunto: il paper non testa covariate; coorte 29–64 kg). Gli autori "
                    "osservano anzi l'assenza di correlazione fra volume di distribuzione e "
                    "peso in un paziente obeso, quindi la scalatura può sottostimare il Cmax.")
        if dialisi == "Emodialisi (HD)":
            note.append("La clearance intradialitica (CL_HD 0,619 L/h) non è modellata: "
                        "somministrare dopo la seduta.")
        return dict(par={'CL': CL, 'V1': V, 'Q': 0, 'V2': 0}, omega=om, sigma_prop=LIM['sigma'],
                    sigma_add=0.0, errore='lineare', t_inf=0.5, nome=nome, note=note,
                    fuori_range=False)

    if gg < 6570:
        if gg < NEONATI['gg_max']:
            CL = NEONATI['CL'] * peso / 1000.0
            V = NEONATI['V'] * peso
            om = {'CL': NEONATI['omega_CL'], 'V1': NEONATI['omega_V']}
            nome = ("Cohen-Wolkowiez M, et al. Pediatr Infect Dis J 2012;31:935-937 "
                    "[20 lattanti < 120 giorni, EG 23–40 settimane, dose singola 6 mg/kg]")
            t_inf = 1.0
            note.append("Dati di dose singola in lattanti pretermine e a termine: nello studio CL e V "
                        "non dipendono da età gestazionale, postnatale o creatinina. Variabilità "
                        "ricavata dall'intervallo pubblicato (CV 20% su CL, 30% su V).")
        else:
            b = _banda_wei(gg)
            p = WEI[b]
            CL = p['CL'] * peso / 1000.0
            V = p['V'] * peso
            om = {'CL': omega_da_cv(100 * p['SD'] / p['CL']), 'V1': 0.25}
            nome = f"Wei XC, et al. J Clin Pharmacol 2020;60(6):768-774 [{b}]"
            fonte = ("Bradley JS, et al. Pediatr Infect Dis J 2014;33:936-939" if gg < 730
                     else "Abdel-Rahman SM, et al. Pediatr Infect Dis J 2008;27:330-334")
            nome += f" (dati originali: {fonte})"
            note.append(f"Volume = Vss pubblicato ({p['V']*1000:.0f} mL/kg, {fonte}), usato in un "
                        "solo compartimento perché il volume centrale non è pubblicato: l'emivita "
                        "risulta più corta di quella dello studio e la valle può essere "
                        "sottostimata. Variabilità del volume assunta (CV 25%).")
        t_inf = 1.0 if gg < 2190 else 0.5
        in_dialisi = dialisi in ("Emodialisi (HD)", "Dialisi Peritoneale (CCPD)")
        eg = egfr
        if eg is None and crea:
            # stessa formula che l'app sceglie per l'età (neonatale, bedside, CKiD-U25...)
            chiave = renal.formula_raccomandata(eta, eg_sett, gg)[0]
            eg = renal._egfr_creatinina(chiave, eta, sesso, peso, altezza, crea, eg_sett)
        tetto = IRC_TETTO.get(dialisi)
        if tetto is not None:
            eg = tetto if eg is None else min(eg, tetto)
        eg_att = renal.egfr_atteso_eta(gg, eg_sett, peso, altezza, sesso)
        if eg_att is None and (in_dialisi or tetto is not None):
            # In dialisi o con una fascia dichiarata a mano la riduzione va applicata comunque:
            # senza altezza si usa la scala non indicizzata di Rhodin, che è più alta e quindi
            # taglia la clearance un po' più del dovuto. Saltare la correzione qui darebbe una
            # clearance tripla in un bambino in emodialisi.
            eg_att = renal.gfr_maturo_70kg(gg, eg_sett)
            note.append("Altezza o sesso mancanti: l'eGFR atteso per l'età non è calcolabile su "
                        "superficie corporea, quindi la correzione usa la scala per 70 kg di peso "
                        "(Rhodin 2009) e riduce la clearance un po' più del dovuto. "
                        "Inserire l'altezza per la stima corretta.")
        elif eg_att is None:
            note.append("Altezza mancante: non si può indicizzare per superficie corporea l'eGFR "
                        "fisiologico atteso per l'età (Rhodin 2009 lo standardizza per 70 kg di peso), "
                        "quindi la correzione per la funzione renale non è stata applicata. "
                        "Inserire l'altezza per ottenerla.")
        if eg_att is None:
            pass
        elif in_dialisi:
            # sotto i 12 anni il modello di Lim non si applica: resta il fattore della dialisi
            f = fattore_renale_dapto(0, eg_att, dialisi=True)
            CL *= f
            note.append(f"Dialisi fuori dalla fascia di Lim 2021 (12–17 anni): CL × {f:.2f} "
                        f"(Dvorchik 2004, CL in dialisi 0,269 L/h). "
                        f"Somministrare dopo la seduta di emodialisi.")
        elif eg is not None and eg < eg_att:
            f = fattore_renale_dapto(eg, eg_att)
            CL *= f
            if gg < 1096:
                note.append("Sotto i 3 anni il riferimento renale per l'età poggia sulla massa magra "
                            "di Al-Sallami, costruita su dati da 3 a 29 anni: in questa fascia è "
                            "un'estrapolazione.")
            note.append(f"Funzione renale: CL × {f:.2f} (eGFR {eg:.0f} contro {eg_att:.0f} "
                        f"mL/min/1,73 m² attesi all'età; Dvorchik 2004, popPK adulto per analogia)."
                        + (f" Fascia dichiarata \"{dialisi}\": usato il tetto di {tetto:.0f}."
                           if tetto is not None and eg == tetto else ""))
    else:
        clcr = renal.cockcroft_gault(eta, peso, crea, sesso) or 60.0
        CL = SORALUCE['CLNR'] + SORALUCE['CLR_theta'] * (clcr / SORALUCE['Clcr_ref'])
        V = SORALUCE['V']
        om = {'CL': SORALUCE['omega_CL'], 'V1': SORALUCE['omega_V']}
        nome = (f"Soraluce A, et al. Int J Antimicrob Agents 2018;52(2):158-165 "
                f"[adulto in terapia intensiva; ClCr CG {clcr:.0f} mL/min]")
        t_inf = 0.5
    if crrt:
        CLEC = Sc * Qef
        CL += CLEC
        note.append(f"CRRT: CL extracorporea = Sc × Qef = {CLEC:.3f} L/h aggiunta.")
    return dict(par={'CL': CL, 'V1': V, 'Q': 0, 'V2': 0}, omega=om, sigma_prop=0.12 if gg < 6570 else SORALUCE['sigma'],
                sigma_add=0.0, t_inf=t_inf, nome=nome, note=note, fuori_range=fuori)


# ============================================================
# CIPROFLOXACINA
# ============================================================
# Adulto: Forrest A, et al. Antimicrob Agents Chemother 1993;37:1065-1072,
#   Tabella 2 (74 adulti acutamente malati, IT2S): V1 0,69 L/kg (CV 26%),
#   Vp stampato 0,51 L/kg (33%), CLd 38 L/h/1,73 m² (24%), CLT 17 L/h/1,73 m² (44%);
#   CLT (L/h) = (0,00145·CLCR + 0,167)·peso, CLCR in mL/min/1,73 m² (metodo di Jelliffe).
#   Errore residuo: il paper (p. 1066) dice solo che "the SD of the observations were
#   linearly related (with a positive slope) to the true value", cioè un errore combinato
#   su scala naturale, e non ne pubblica né intercetta né pendenza. Il valore 0,15 usato
#   qui come errore proporzionale è quindi ASSUNTO; l'ordine di grandezza è compatibile
#   con il ME ± SD −0,01 ± 0,3 µg/mL della Figura 6 (verifica del 28/12/2026 sul PDF).
#   La scala è quella naturale, quindi errore='lineare'.
#   Vp: si usa 1,05 L/kg al posto dello 0,51 stampato (scelta di Marcello, 28/12/2026).
#   È una correzione dedotta, non un'errata corrige degli autori. Con 0,51 i parametri medi
#   a 70 kg danno t1/2β 3,7 h e Vβ 1,31 L/kg contro 6,5 h e 2,0 L/kg della stessa tabella;
#   con 1,05 danno 5,9 h e 2,05 L/kg. La Tabella 3 (V1 46 L, Vss 121 L, 29 pazienti) porta
#   a 1,07 L/kg. Anche il campo pubblicato di Vp (0,2–2,0 L/kg) con CV 33% è compatibile
#   con una media di 1,05 (massimo a 2,7 SD) e non di 0,51 (massimo a 8,9 SD).
# Pediatria: Rajagopalan P, Gastonguay MR. J Clin Pharmacol 2003;43:698-710
#   (150 pazienti 0,27–16,9 anni): CL = 30,3·(WT/70)^0,75·(1+0,045·(età−2,5)),
#   Vc = 56,7·(WT/70), Vp = 89,8·(WT/70), Q = 37,5·(WT/70)^0,75.
#   IIV per parametro non riportata nell'abstract (intervallo 22,5–49,8%):
#   valori assunti sotto, da sostituire con la tabella del full text.

# Hirt D, et al. Eur J Clin Pharmacol 2021;77:1687-1695 (189 bambini 0,01–17,8 anni,
#   EV e orale; Tabella 2, modello finale costruzione + validazione):
#   CL = 9,07·(BW/20)^0,75·(eGFR/199)^0,337·(età/7,3)^0,0828 L/h
#   V2 (centrale) = 26,5·BW/20; Q = 3,9·(BW/20)^0,75; V3 = 17,4·BW/20
#   IIV solo su CL (ω 0,347); errore proporzionale 0,423. eGFR con Schwartz.
HIRT = {'CL': 9.07, 'Vc': 26.5, 'Q': 3.9, 'Vp': 17.4, 'egfr_ref': 199.0, 'egfr_exp': 0.337,
        'age_ref': 7.3, 'age_exp': 0.0828, 'omega': {'CL': 0.347}, 'sigma_prop': 0.423,
        'errore': 'lineare'}
CIPRO_MODELLI = ['Hirt 2021 — pediatrico 0–18 anni (eGFR, età)', 'Rajagopalan 2003 — pediatrico 3 mesi–17 anni',
                 'Forrest 1993 — adulto acutamente malato']

# Tabella II del modello finale (28/12/2026, letta sul PDF). Il paper pubblica VARIANZE:
# ω² CL 0,0901, VC 0,120, VP 0,0963, Q 0,165, da cui le SD su scala log qui sotto
# (IIV esponenziale); σ² proporzionale 0,0711 per la via endovenosa (0,166 per l'orale) e
# σ² additivo 0,00169, da cui 0,2666 e 0,0411 nell'errore combinato Cij = Ĉij(1+εp) + εa.
# Prima gli omega erano valori assunti (0,40/0,40/0,30/0,30).
# Il modello ha anche covarianze fra gli effetti casuali (correlazioni VC-CL 0,69,
# Q-VC 0,80, Q-VP 0,79, VP-VC 0,56): PIGATO stima i parametri con omega indipendenti e
# non le usa. La clearance della creatinina è stata testata e non inclusa; gli autori
# scrivono che il modello non va usato nell'insufficienza renale moderata o grave.
RAJAGOPALAN = {'CL': 30.3, 'Vc': 56.7, 'Vp': 89.8, 'Q': 37.5, 'age_eff': 0.045,
               'omega': {'CL': 0.0901 ** 0.5, 'V1': 0.120 ** 0.5, 'Q': 0.165 ** 0.5,
                         'V2': 0.0963 ** 0.5},
               'sigma_prop': 0.0711 ** 0.5, 'sigma_add': 0.00169 ** 0.5,
               'sigma_prop_orale': 0.166 ** 0.5}
FORREST = {'V1': 0.69, 'Vp': 1.05, 'Vp_stampato': 0.51, 'CLd_173': 38.0,
           'omega': {'CL': omega_da_cv(44), 'V1': omega_da_cv(26), 'Q': omega_da_cv(24), 'V2': omega_da_cv(33)},
           'sigma_prop': 0.15, 'errore': 'lineare'}
PD_CIPRO = {'AUC_MIC_target': 125}
CIPRO_FRAZ_RENALE_100 = 0.145 / (0.145 + 0.167)   # quota renale di CLT a CLCR 100 (Forrest)


def prior_cipro(sesso, gg, peso, crea, crrt, Sc, Qef, altezza=None, egfr=None, modello=None, **_):
    eta = gg / 365.25
    note = []
    fuori = False
    if modello is None:
        modello = CIPRO_MODELLI[2] if eta >= 18 else CIPRO_MODELLI[0]
    errore = 'log'
    if modello.startswith('Hirt'):
        h = HIRT
        errore = h.get('errore', 'log')
        fw = peso / 20.0
        # Hirt calcola l'eGFR con la formula di Schwartz del 1976 (k 0,55), non con quella
        # rivista del 2009 (k 0,413) che l'app usa altrove: passare al modello la stima rivista
        # abbassa l'eGFR del 25% e la clearance tipica del 9% ((0,413/0,55)^0,337).
        eg_schwartz = renal.schwartz_1976(altezza, crea)
        eg = eg_schwartz or egfr or h['egfr_ref']
        CL = h['CL'] * fw ** 0.75 * (eg / h['egfr_ref']) ** h['egfr_exp'] * (max(eta, 0.01) / h['age_ref']) ** h['age_exp']
        par = {'CL': CL, 'V1': h['Vc'] * fw, 'Q': h['Q'] * fw ** 0.75, 'V2': h['Vp'] * fw}
        om = dict(h['omega'])
        sp, sa = h['sigma_prop'], 0.0
        nome = (f"Hirt D, et al. Eur J Clin Pharmacol 2021;77:1687-1695 [0,01–17,8 anni; "
                f"eGFR {eg:.0f} mL/min/1,73 m²]")
        if eg_schwartz:
            note.append("eGFR ricalcolato con la formula di Schwartz del 1976 (0,55 × altezza/creatinina, "
                        f"{eg:.0f} mL/min/1,73 m²), quella citata da Hirt: il modello è costruito su quella "
                        "scala. La costante 0,55 è assunta per tutte le età, perché l'articolo non dice "
                        "quale valore abbia usato per lattanti e adolescenti: sotto l'anno la "
                        "letteratura su quella formula dà 0,45, che abbasserebbe l'eGFR del 18% "
                        "e la clearance tipica di circa il 6%.")
        elif egfr:
            note.append("Altezza o creatinina mancanti: usato l'eGFR calcolato dall'app, che viene da una "
                        "formula diversa da quella di Hirt (Schwartz 1976). Assunzione dichiarata.")
        else:
            note.append("eGFR non disponibile: usato il valore di riferimento del modello (199), che è "
                        "l'eGFR mediano della sua popolazione, non un valore normale.")
        if eg < 60:
            note.append("Nella coorte di Hirt solo 4 bambini avevano un eGFR sotto 60 mL/min/1,73 m² e gli "
                        "autori dichiarano di non poter stimare l'effetto dell'insufficienza renale: sotto "
                        "quel valore la clearance è un'estrapolazione.")
        note.append("Variabilità individuale stimata solo su CL, come nel modello pubblicato.")
        if eta > 18:
            fuori = True
            note.append("Età oltre la popolazione del modello (0–18 anni).")
    elif modello.startswith('Forrest'):
        clcr = egfr if egfr else (renal.ckd_epi_2021(eta, crea, sesso) or 90.0)
        bsa = renal.bsa_mosteller(peso, altezza)
        if not bsa:
            bsa = 1.73
            note.append("Altezza non disponibile: BSA assunta 1,73 m² per la clearance intercompartimentale "
                        "(Forrest la riporta per 1,73 m²).")
        CL = (0.00145 * clcr + 0.167) * peso
        par = {'CL': CL, 'V1': FORREST['V1'] * peso, 'Q': FORREST['CLd_173'] * bsa / 1.73,
               'V2': FORREST['Vp'] * peso}
        om = dict(FORREST['omega'])
        sp, sa = FORREST['sigma_prop'], 0.0
        errore = FORREST['errore']
        note.append("Volume periferico 1,05 L/kg al posto dello 0,51 stampato nella Tabella 2 di Forrest: "
                    "correzione dedotta da emivita, Vβ e Vss dello stesso articolo. Errore residuo del 15% "
                    "assunto: l'articolo non ne pubblica il valore.")
        nome = (f"Forrest A, et al. Antimicrob Agents Chemother 1993;37:1065-1072 "
                f"[adulto acutamente malato; CLCR {clcr:.0f} mL/min/1,73 m²]")
        if eta < 18:
            fuori = True
            note.append("Modello dell'adulto applicato sotto i 18 anni.")
    else:
        if gg < 100:
            fuori = True
            note.append("Età < 3 mesi: fuori dalla popolazione di Rajagopalan (0,27–16,9 anni).")
        r = RAJAGOPALAN
        fw = peso / 70.0
        CL = r['CL'] * fw ** 0.75 * (1 + r['age_eff'] * (eta - 2.5))
        par = {'CL': CL, 'V1': r['Vc'] * fw, 'Q': r['Q'] * fw ** 0.75, 'V2': r['Vp'] * fw}
        if egfr is not None and egfr < 100:
            f = (1 - CIPRO_FRAZ_RENALE_100) + CIPRO_FRAZ_RENALE_100 * egfr / 100.0
            par['CL'] *= f
            note.append(f"eGFR {egfr:.0f} mL/min/1,73 m²: CL × {f:.2f} sulla quota renale "
                        f"(46% a CLCR 100, da Forrest 1993). Assunzione: Rajagopalan ha testato "
                        f"la clearance della creatinina e non l'ha inclusa, e dichiara che il "
                        f"modello non va usato nell'insufficienza renale moderata o grave.")
            if egfr < 60:
                fuori = True
                note.append("eGFR sotto 60 mL/min/1,73 m²: gli autori escludono esplicitamente "
                            "l'uso del modello nell'insufficienza renale moderata o grave, quindi "
                            "la stima va considerata fuori dal campo di validità.")
        om = dict(r['omega'])
        sp, sa = r['sigma_prop'], r['sigma_add']
        nome = "Rajagopalan P, Gastonguay MR. J Clin Pharmacol 2003;43:698-710 [0,27–16,9 anni]"
        note.append("Variabilità individuale per parametro assunta (abstract: 22,5–49,8%).")
    if crrt:
        CLEC = Sc * Qef
        par['CL'] += CLEC
        note.append(f"CRRT: CL extracorporea = Sc × Qef = {CLEC:.3f} L/h aggiunta.")
    return dict(par=par, omega=om, sigma_prop=sp, sigma_add=sa, errore=errore, t_inf=1.0,
                nome=nome, note=note, fuori_range=fuori)


def _it(x, dec=1):
    return f"{x:.{dec}f}".replace('.', ',')


# ============================================================
# DALBAVANCINA
# ============================================================

DALBA_MODELLI = {
    # Modello finale DALMATA_F6_S3_priorV3 (Monolix 2024R1, 26/11/2026; 42 cicli, 184
    # concentrazioni). V3 stimato con priori lognormale (7,2 L a 70 kg, SD 0,5 su scala log,
    # dal compartimento profondo di Carrothers 2020): qui è un valore fisso, omega 0.
    'Mariani — pediatrico, allometrico (Gaslini)': {
        'CL': 0.0352, 'V1': 2.68, 'Q': 1.02, 'V2': 5.13, 'Q3': 0.00786, 'V3': 7.45,
        'allometria': True,
        # errore residuo proporzionale su scala lineare (Monolix "proportional", b = 0,327);
        # nel modello finale l'errore esponenziale non convergeva
        'omega': {'CL': 0.277, 'V1': 0.480}, 'sigma': 0.327, 'errore': 'lineare',
        'nome': ("Modello Mariani (IRCCS Gaslini, non pubblicato; 3 cmt, allometria, "
                 "IIV su CL e V1, priori su V3)"),
    },
    'Cojutti 2021 — adulti, osteoarticolare': {
        'CL': 0.106, 'V1': 17.4, 'Q': 0.103, 'V2': 15.1, 'allometria': False,
        # Tabella 3 del paper: IIV CV% 36,21 / 44,27 / 130,46 / 62,34. Q resta fisso
        # (CV 130%, RSE 37%: non identificabile con campionamento sparso).
        'omega': {'CL': omega_da_cv(36.21), 'V1': omega_da_cv(44.27), 'V2': omega_da_cv(62.34)},
        # Tabella 3: b (proportional) = 0,18 (Monolix) -> errore proporzionale su scala lineare
        'sigma': 0.18, 'errore': 'lineare',
        'nome': ("Cojutti PG, et al. Antimicrob Agents Chemother 2021;65(5):e02260-20 "
                 "(adulti, osteoarticolare, n=15; nessuna covariata nel modello finale)"),
    },
    'Baiardi 2025 — adulti, trattamento prolungato, allometrico': {
        'CL': 0.0273, 'V1': 3.6, 'Q': 0.0225, 'V2': 6.4, 'allometria': True,
        'omega': {'CL': omega_da_cv(22.0), 'V1': omega_da_cv(17.3), 'Q': omega_da_cv(55.9),
                  'V2': omega_da_cv(30.1)},
        # Tabella 2: b, "Residual error (proportional)" = 0,144 -> scala lineare
        'sigma': 0.144, 'errore': 'lineare',
        'nome': ("Baiardi G, et al. Antibiotics 2025;14:190 (adulti, n=30, ClCr>30 mL/min; "
                 "allometria, riferimento 70 kg assunto, mediana coorte 72 kg)"),
    },
}
# Modello Mariani v1 (2 cmt, nlmixr2, agosto 2026), sostituito dal finale a 3 compartimenti il
# 28/12/2026: resta solo per i test di regressione contro mapbayr del 24/11/2026.
DALBA_MODELLI_RITIRATI = {
    'Mariani — pediatrico, allometrico (Gaslini)': {
        'CL': 0.0305, 'V1': 4.81, 'Q': 0.0081, 'V2': 4.81, 'allometria': True,
        'omega': {'CL': 0.198}, 'sigma': 0.375,
        'nome': "Modello Mariani v1 (IRCCS Gaslini, 2 cmt; sostituito dal modello finale)",
    },
}

DALBA_FU = 0.07
DALBA_TARGET_FAUC_MIC = 111.1      # fAUC24/MIC, Cojutti 2021
DALBA_MIC_DEFAULT = 0.25           # breakpoint EUCAST, stafilococchi: forecast e referto di consulenza
DALBA_MIC_OPZIONI = {
    'EUCAST v16.1 · 0,25 mg/L': DALBA_MIC_DEFAULT,
    'Cojutti 2021 · 0,125 mg/L': 0.125,
}


def prior_dalba(peso, modello, ritirato=False, **_):
    p = (DALBA_MODELLI_RITIRATI if ritirato else DALBA_MODELLI)[modello]
    note = []
    chiavi = [k for k in ('CL', 'V1', 'Q', 'V2', 'Q3', 'V3') if p.get(k)]
    if p['allometria']:
        fw = peso / 70.0
        par = {k: p[k] * (fw ** 0.75 if k in ('CL', 'Q', 'Q3') else fw) for k in chiavi}
        note.append("Allometria: le clearance × (peso/70)^0,75; i volumi × peso/70.")
    else:
        par = {k: p[k] for k in chiavi}
        note.append("Modello senza covariata di peso: valori di popolazione fissi.")
    if par.get('Q3'):
        t = emivite(par)
        note.append(f"Tre compartimenti: emivite {_it(t[0])} h, {_it(t[1] / 24)} e "
                    f"{_it(t[2] / 24)} giorni; Vss {_it(volume_stazionario(par))} L. "
                    "Dai livelli del paziente si stimano solo CL e V1.")
    return dict(par=par, omega=dict(p['omega']), sigma_prop=p['sigma'], sigma_add=0.0,
                errore=p.get('errore', 'log'), t_inf=0.5, nome=p['nome'], note=note, fuori_range=False)


def dalba_soglia_auc(target_auc_mic, mic, fu):
    """Concentrazione totale media equivalente a fAUC24/MIC = target."""
    return (target_auc_mic * mic) / (24.0 * fu)


def dalba_soglia_4xmic(mic, fu):
    """100% fT > 4×MIC (Baiardi 2025): soglia totale = 4·MIC/fu."""
    return 4.0 * mic / fu


# Soglia unica di forecast (valori predefiniti) e referto di consulenza: 16,53 mg/L
DALBA_SOGLIA_DEFAULT = round(dalba_soglia_auc(DALBA_TARGET_FAUC_MIC, DALBA_MIC_DEFAULT, DALBA_FU), 2)


# ============================================================
# AMINOGLICOSIDI
# ============================================================
# Gentamicina — Llanos-Paez CC, et al. Antimicrob Agents Chemother
#   2017;61:e00205-17 (423 bambini oncologici, 0,2–18 anni; 2 cmt):
#   CL = 5,77·(GFRmat/100)·(Scr_attesa/Scr)^0,55
#   GFRmat = (FFM/70)^0,75 · PMA^3,33/(55,4^3,33 + PMA^3,33) · 112
#   V1 = 21,6·FFM/70; Q = 0,62·(FFM/70)^0,75; V2 = 13,8·FFM/70
#   BSV CL 16% (BOV 20,7%), V1 21,5%, V2 62,4%; residuo 27,5% + 0,04 mg/L
# Amikacina — Alhadab AA, et al. Antimicrob Agents Chemother 2018;62:e01781-17
#   (34 bambini oncologici, 1–18 anni; 2 cmt, allometria a 70 kg):
#   CL 11,1 L/h, V1 30,2 L, Q 4,26 L/h, V2 14,9 L; BSV CL 33%, V1 63,1%.
#   Residuo riportato "2,28% CV" (verosimilmente refuso): qui assunto 25% + 0,5 mg/L.
# Tobramicina FC — Hennig S, et al. Br J Clin Pharmacol 2008;65:502-510
#   (35 bambini con fibrosi cistica, 0,5–17,9 anni): CL 6,37 L/h/70 kg^0,75,
#   Vc 18,7 L/70 kg, Q 0,39 L/h, Vper 1,32 L; BSV CL 11,7% (BOV 6,5%),
#   Vc 11,7%, Vper 42%; residuo 19%.

AMINO_MODELLI = {
    'Gentamicina': ['Llanos-Paez 2017 — oncologia pediatrica'],
    'Amikacina': ['Alhadab 2018 — oncologia pediatrica',
                  'Llanos-Paez 2017 (gentamicina) — per analogia di classe'],
    'Tobramicina': ['Llanos-Paez 2017 (gentamicina) — per analogia di classe',
                    'Hennig 2008 — fibrosi cistica'],
}

# Soglie di default (PIGATO TDM, §4.4; tdm_data.json)
AMINO_SOGLIE = {
    # valle: finestra libera per il ridosaggio (PIGATO TDM §4.4); picco: intervallo pratico
    # pediatrico da tdm_data.json (genta/tobra 15–20 mg/L; amikacina 20–50 mg/L)
    'Gentamicina': {'valle': 1.0, 'cmax_mic': (8, 10), 'picco': (15, 20), 'tox_valle': 2.0},
    'Tobramicina': {'valle': 1.0, 'cmax_mic': (8, 10), 'picco': (15, 20), 'tox_valle': 2.0},
    'Amikacina':   {'valle': 5.0, 'cmax_mic': (8, 10), 'picco': (20, 50), 'tox_valle': 5.0},
}


def _llanos_paez(gg, peso, altezza, crea, sesso, eg_sett):
    eta = gg / 365.25
    ffm = renal.ffm(peso, altezza, eta, sesso)
    pma = renal.pma_settimane(gg, eg_sett)
    gfrmat = (ffm / 70.0) ** 0.75 * pma ** 3.33 / (55.4 ** 3.33 + pma ** 3.33) * 112.0
    scr_att = renal.creatinina_attesa_umol(eta, sesso)
    scr = crea * renal.MGDL_TO_UMOL
    # Regola degli autori (Tabella 2 e nota, PDF letto il 28/12/2026): una creatinina misurata
    # sotto 30 µmol/L (0,34 mg/dL) viene sostituita con quella attesa per età e sesso, perché
    # sotto quel valore il dosaggio non è attendibile e il rapporto gonfierebbe la clearance.
    scr_sostituita = scr < 30.0
    if scr_sostituita:
        scr = scr_att
    CL = 5.77 * (gfrmat / 100.0) * (scr_att / scr) ** 0.55
    par = {'CL': CL, 'V1': 21.6 * ffm / 70.0, 'Q': 0.62 * (ffm / 70.0) ** 0.75, 'V2': 13.8 * ffm / 70.0}
    info = (f"FFM {ffm:.1f} kg (Al-Sallami); PMA {pma:.0f} sett.; GFR maturativo {gfrmat:.0f} mL/min; "
            f"creatinina attesa {scr_att:.0f} µmol/L vs misurata {crea * renal.MGDL_TO_UMOL:.0f} µmol/L")
    if scr_sostituita:
        info += ("; creatinina misurata sotto 30 µmol/L, sostituita con quella attesa per età e "
                 "sesso come fanno gli autori del modello")
    om = {'CL': omega_da_cv((16.0 ** 2 + 20.7 ** 2) ** 0.5), 'V1': omega_da_cv(21.5), 'V2': omega_da_cv(62.4)}
    return par, om, info


def prior_amino(farmaco, modello, sesso, gg, peso, altezza, crea, crrt, Sc, Qef, eg_sett=None, **_):
    eta = gg / 365.25
    note = []
    fuori = False
    if modello.startswith('Llanos-Paez'):
        if not altezza:
            raise ValueError("Il modello Llanos-Paez richiede l'altezza (massa magra).")
        par, om, info = _llanos_paez(gg, peso, altezza, crea, sesso, eg_sett)
        note.append(info)
        sp, sa = 0.275, 0.04
        nome = ("Llanos-Paez CC, et al. Antimicrob Agents Chemother 2017;61:e00205-17 "
                "[bambini oncologici 0,2–18 anni]")
        if farmaco != 'Gentamicina':
            nome += f" — applicato a {farmaco.lower()} per analogia di classe"
        if eta < 0.2 or eta > 18.5:
            fuori = True
            note.append("Età fuori dalla popolazione del modello (0,2–18 anni).")
    elif modello.startswith('Alhadab'):
        fw = peso / 70.0
        par = {'CL': 11.1 * fw ** 0.75, 'V1': 30.2 * fw, 'Q': 4.26 * fw ** 0.75, 'V2': 14.9 * fw}
        om = {'CL': omega_da_cv(33.0), 'V1': omega_da_cv(63.1)}
        sp, sa = 0.25, 0.5
        nome = ("Alhadab AA, et al. Antimicrob Agents Chemother 2018;62:e01781-17 "
                "[34 bambini oncologici 1–18 anni]")
        note.append("Nessuna covariata renale nel modello: con funzione renale ridotta il prior "
                    "sovrastima la CL e il livello sposta la stima. Residuo assunto (25% + 0,5 mg/L).")
        if eta < 1 or eta > 18.5:
            fuori = True
            note.append("Età fuori dalla popolazione del modello (1–18 anni).")
    else:  # Hennig 2008
        fw = peso / 70.0
        par = {'CL': 6.37 * fw ** 0.75, 'V1': 18.7 * fw, 'Q': 0.39, 'V2': 1.32}
        om = {'CL': omega_da_cv((11.7 ** 2 + 6.47 ** 2) ** 0.5), 'V1': omega_da_cv(11.66)}
        sp, sa = 0.19, 0.0
        nome = ("Hennig S, et al. Br J Clin Pharmacol 2008;65:502-510 "
                "[fibrosi cistica 0,5–17,9 anni]")
        note.append("Variabilità del modello molto bassa (pazienti FC stabili): il prior pesa molto; "
                    "fuori dalla FC usare il modello per analogia di classe.")
        note.append("Q e Vper non sono scalati sul peso: il paper standardizza a 70 kg solo CL e Vc "
                    "(Tabella 2 e Risultati). Sotto i 10 kg il compartimento periferico resta quello "
                    "dell'adulto e la coda a 24 h è più alta.")
        if eta < 0.5 or eta > 18.5:
            fuori = True
            note.append("Età fuori dalla popolazione del modello (0,5–17,9 anni).")
    if crrt:
        CLEC = Sc * Qef
        par['CL'] += CLEC
        note.append(f"CRRT: CL extracorporea = Sc × Qef = {CLEC:.3f} L/h aggiunta.")
    return dict(par=par, omega=om, sigma_prop=sp, sigma_add=sa, t_inf=0.5, nome=nome,
                note=note, fuori_range=fuori)


VERIFICA = """
Revisione completa dei modelli sulle fonti (28/12/2026)
- Tipo di errore residuo corretto in: Hirt 2021 (proporzionale 0,423), Cojutti 2021
  (Tabella 3, b proporzionale 0,18), Baiardi 2025 (Tabella 2, b proporzionale 0,144).
  Prima erano trattati come log-normali.
- Confermati: Llanos-Paez 2017 (prop. 27,5% + add. 0,04; parametri, FFM Al-Sallami, PMA in
  settimane, BSV 16% e BOV 20,7% su CL, BSV V1 21,5%, V2 62,4%, Q senza IIV), Hennig 2008
  (esponenziale 19%; Q e Vper non scalati sul peso, come nel paper), Rajagopalan 2003
  (combinato), Ye 2022 (Tabella 4 riga per riga),
  Baiardi 2025 e Cojutti 2021 (parametri e IIV).
- Soraluce 2018 (28/12/2026, Figura 1 del PDF): lo 0,123 della riga "RE additive (log-scale)"
  è una varianza, quindi la SD su scala log è 0,351. Il paper non lo dichiara; la misura sta
  nel commento sopra SORALUCE. Prima era usato come SD: la CL stimata dell'adulto si sposta
  del 10-20% verso il prior, e con una valle bassa cala del 3%.
- Lim 2021 (28/12/2026, Tabella 3 su PMC7887886): l'errore del plasma è "Proportional
  error, plasma, %" 8,5%, quindi proporzionale su scala lineare (prima log-normale: la CL
  stimata cambia dell'1-3%, fino al 16% con una valle molto alta). Il paper non testa
  covariate: la scalatura lineare su 40 kg resta un'assunzione di PIGATO.
- Hirt 2021 (28/12/2026, Tabella 2 riletta sul PDF): residuo proporzionale 0,423 (dataset di
  costruzione più validazione), omega CL 0,347, allometria riferita a 20 kg, covariate
  incluse peso, eGFR ed età: tutto coincide con l'app.
- Forrest 1993 (28/12/2026, PDF dell'articolo PK, AAC 1993;37:1065-1072): lo 0,15 non è nel
  paper. Gli autori descrivono l'errore residuo come SD linearmente legata al valore vero
  (quindi combinato su scala naturale) senza pubblicarne i coefficienti: 0,15 resta assunto.
  Nella Tabella 2 il Vp di 0,51 L/kg non si concilia con il t1/2β di 6,5 h e il Vβ di
  2,0 L/kg della stessa tabella: con i parametri medi a 70 kg danno 3,7 h e 1,31 L/kg,
  mentre con Vp 1,05 L/kg si avvicinano (5,9 h e 2,05 L/kg), in accordo con la Tabella 3
  (V1 46 L, Vss 121 L, cioè Vp 1,07 L/kg). Per scelta di Marcello il modello usa 1,05:
  correzione dedotta, dichiarata nel referto. Errore ora su scala lineare, come nel paper.
- Rajagopalan 2003 (28/12/2026, Tabella II del PDF): le IIV non sono più assunte. Il paper
  pubblica varianze (ω² CL 0,0901, VC 0,120, VP 0,0963, Q 0,165): le SD su scala log passano
  da 0,40/0,40/0,30/0,30 a 0,300/0,346/0,406/0,310. L'errore combinato (σ² proporzionale EV
  0,0711, additivo 0,00169) dà 0,2666 e 0,0411, che confermano lo 0,27 e lo 0,04 in uso.
  Per la via orale il proporzionale sarebbe 0,407, non usato qui perché il TDM è endovenoso.
  Restano fuori le covarianze fra effetti casuali (Q-VC 0,80, Q-VP 0,79, VC-CL 0,69).
  La dose endovenosa della Tabella V per AUC 13 mg·h/L è riprodotta entro lo 0,12%.
- Wei 2020 (28/12/2026, PDF): non è un modello di popolazione. "All the pharmacokinetic data
  were obtained from 2 previously published studies" (Bradley 2014 e Abdel-Rahman 2008) e
  l'analisi usa solo la CL con AUC = dose/CL. La Tabella 1 dà la CL media e la sua SD per
  fascia, che coincidono con le fonti primarie; volumi ed errore residuo non sono nel paper.
- Volumi della daptomicina pediatrica (28/12/2026, PDF delle due fonti primarie): il Vss
  pubblicato sostituisce i valori assunti. Bradley 2014 Tab. 1: 127,7 / 134,9 / 121,7 mL/kg
  a 3-6 / 7-12 / 13-24 mesi (prima 170/170/110). Abdel-Rahman 2008 Tab. 2: 0,13 / 0,12 /
  0,11 L/kg a 2-6 / 7-11 / 12-17 anni (prima 0,11 per tutte e tre). Nessuno dei due pubblica
  il volume centrale né l'errore residuo, che resta assunto (0,12). L'omega del volume resta
  0,25 assunto: le dispersioni pubblicate (CV 9-25%) vengono da gruppi di 5-8 bambini con
  dose singola. Le due fonti non concordano sull'effetto dell'età: Bradley lo vede fra i più
  piccoli, Abdel-Rahman non lo trova fra 2 e 17 anni.
- Lim 2021: gli autori osservano l'assenza di correlazione fra volume e peso in un paziente
  obeso, quindi la scalatura lineare su 40 kg può sottostimare il Cmax: dichiarato nel referto.
- Riferimento renale della daptomicina (28/12/2026, Tabella 2 del PDF di Rhodin 2009): l'articolo
  pubblica tre serie di parametri, una per descrittore di taglia, e la 112 / 55,4 / 3,33 che
  l'app usava è quella empirica, con esponente 0,632 sulla MASSA MAGRA, mentre veniva applicata
  al peso totale con esponente 3/4. Le altre due sono la teorica (121 mL/min, TM50 47,7, Hill
  3,40, esponente 0,75 sulla massa grassa normale, preferita dagli autori) e quella per
  superficie corporea (101, 52,7, 3,30). Qui si usa la serie empirica con la FFM di Al-Sallami,
  perché è completamente specificata: la teorica richiede la massa grassa normale, di cui
  l'articolo non dà la frazione di grasso. È anche la serie che Llanos-Paez usa per la
  gentamicina. Corretta anche l'unità, perché Rhodin standardizza per 70 kg e non per 1,73 m²:
  il riferimento viene indicizzato (× 1,73/BSA di Mosteller). Senza altezza o sesso la
  correzione continua da eGFR non si applica più e il referto lo dichiara, mentre in dialisi o
  con una fascia di insufficienza renale dichiarata a mano la riduzione resta, con la scala per
  70 kg, che taglia un po' più del dovuto (saltarla darebbe una clearance tripla in un bambino in
  emodialisi). Valori del riferimento: 31,8 mL/min/1,73 m² nel neonato a termine da 3,5 kg, 69,7
  a 6 mesi, 89,3 a 1 anno, 92,8 nell'adulto.
- Gentamicina, Llanos-Paez 2017 (28/12/2026, Tabella 2 e nota del PDF): parametri, FFM di
  Al-Sallami, esponente 0,75 su FFM nella funzione di maturazione, divisione per 100 e esponente
  0,55 sulla creatinina coincidono con l'articolo, e TM50, Hill e GFR maturo sono fissati dagli
  autori su Rhodin, non stimati. Mancava la loro regola sulla creatinina: una misurata sotto
  30 µmol/L (0,34 mg/dL) viene sostituita con quella attesa per età e sesso. Senza quella regola
  la clearance del lattante con creatinina molto bassa usciva gonfiata (+11% a 18 µmol/L, di più
  sotto). Caso di verifica A16 aggiunto per questa regola.
- Ciprofloxacina, eGFR del modello di Hirt (28/12/2026, PDF): gli autori calcolano l'eGFR con la
  formula di Schwartz del 1976 (voce 13 della bibliografia; k non riportato), non con quella
  rivista del 2009 che l'app usa altrove. Con la rivista (k 0,413) l'eGFR esce il 25% più basso
  e la clearance tipica il 9% più bassa ((0,413/0,55)^0,337), con un'AUC prevista il 10% più
  alta. Il ramo Hirt ricalcola ora l'eGFR con 0,55 × altezza/creatinina e lo dichiara; la k
  0,55 per tutte le età è un'assunzione. Il 199 della Tabella 2 è l'eGFR mediano della coorte
  (campo 24–1041), non un valore normale: non va sostituito con 120. Sotto 60 mL/min/1,73 m² il
  modello è un'estrapolazione dichiarata (nella coorte solo 4 bambini).
- Restano assunti, perché le fonti non li danno: errore residuo della daptomicina pediatrica
  (0,12) e omega del volume (0,25); errore residuo di Forrest 1993 (0,15); scalatura lineare
  sul peso di Lim 2021; residuo di Alhadab 2018 (il paper stampa 2,28% CV, probabile refuso
  di 22,8%: resta assunto 25% + 0,5 mg/L). Tutti dichiarati nelle note del referto.
- Daptomicina sotto i 4 mesi (28/12/2026): dati osservati di Cohen-Wolkowiez 2012 (20 lattanti
  sotto i 120 giorni, EG 23–40 settimane, dose singola 6 mg/kg, analisi non compartimentale:
  CL 21 mL/h/kg, V 0,21 L/kg, t1/2 6,2 h) al posto dell'estrapolazione dalla banda 3–6 mesi di
  Bradley/Wei. Non è più un uso fuori popolazione. Omega ricavati dall'intervallo pubblicato.
- Daptomicina, riferimento della correzione renale: è l'eGFR atteso per l'età postmestruale
  (Rhodin 2009, la stessa funzione di maturazione del modello Llanos-Paez), non un valore fisso:
  28 mL/min/1,73 m² a termine, 71 a 6 mesi, 93 a 1 anno, 112 nel bambino grande. Con un
  riferimento fisso di 100 la correzione avrebbe tagliato fino al 40% la clearance dei lattanti
  con creatinina normale per la loro età.
- Daptomicina, correzione renale rifatta (scelta di Marcello del 28/12/2026): relazione
  continua di Dvorchik 2004 sull'eGFR al posto dei rapporti di AUC della Tabella 4 di Ye 2022,
  che venivano da simulazioni a q48h e sottostimavano la riduzione di clearance. Nel prior la
  CL scende fino al 35% nei 12–17 anni con funzione renale grave o ESRD, resta pressoché
  invariata sotto i 7 anni. Aggiunto il fattore della dialisi sotto i 12 anni, dove il modello
  di Lim non si applica e prima non c'era alcuna correzione.

Verifica dei parametri sulle fonti primarie (26/10/2026)
- Lim 2021: CLren 22,6, CLnr 158, CL_HD 619 mL/h, Vss 5,9 L, BSV V1 11,2%, knr 8,78%,
  errore 8,5%: coincidono con la tabella del paper (PMC7887886).
- Ye 2022: fattori renali = rapporti di AUC della Tabella 4 (PMC9424659).
- Wei 2020, bande <2 anni: coerenti con Bradley 2014 (CL = dose/AUC).
- Soraluce 2018: Tabella 3 verificata sul PDF (θ renale 0,367; bootstrap 0,366).
- Wei 2020: Tabella 1 verificata sul PDF (CL per fascia). Il paper non riporta volumi
  (superato il 28/12/2026: ora si usa il Vss delle due fonti primarie, vedi sopra).
- Hirt 2021: Tabella 2 verificata sul PDF; modello pediatrico di default per la ciprofloxacina.
- Cojutti 2021: CL 0,106, V1 17,4, Q 0,103, V2 15,1; IIV 36/44/130/62%; residuo 18%.
- Baiardi 2025: CL 0,0273, V1 3,6, Q 0,0225, V2 6,4; IIV 22/17,3/55,9/30,1%; b 0,144.
- Modello Mariani, 28/12/2026: parametri del modello finale DALMATA_F6_S3_priorV3 (26/11/2026),
  uguali alla tabella 2 della bozza; forniti da Marcello, non si verificano sulle fonti.
  Il motore a 3 compartimenti è stato confrontato con l'integrazione numerica delle equazioni
  differenziali (scarto massimo 1,5e-9) e le emivite derivate (1,2 h; 5,1 e 34,9 giorni)
  coincidono con quelle della tabella 2. Il v1 a 2 compartimenti resta nei test di regressione.
- Forrest 1993: Tabella 2 e equazione di CLT (PMC187899). Vp e scala dell'errore residuo
  rivisti il 28/12/2026 sul PDF, vedi sopra.
- Rajagopalan 2003: modello strutturale dall'abstract; IIV per parametro da completare
  (superato il 28/12/2026: Tabella II letta sul PDF, vedi sopra).
- Llanos-Paez 2017, Alhadab 2018, Hennig 2008: tabelle dei paper (PMC5527572,
  PMC5913936, PMC2291370).
- Dalbavancina, breakpoint EUCAST v16.1 Staphylococcus spp.: S ≤0,25 mg/L.
"""

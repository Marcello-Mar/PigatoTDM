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

Fonti, scelte e valori assunti di ogni modello: VERIFICA, in fondo al file, è il testo che l'app
mostra in "Modelli e verifica delle fonti".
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
# dichiarano, ma si ricava dalla Figura 1 del paper, dove il
# rapporto fra il residuo di ln(C) nel pannello b e l'IWRES nel pannello d vale 0,351
# (mediana su 11 punti isolati, campo 0,336-0,362); sui 35 punti misurabili la SD 0,351 ne
# riconcilia 30, la SD 0,123 nessuno, perché servirebbero IWRES fino a 9, fuori dall'asse.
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
# riprende i dati, e le sue CL coincidono riga per riga con le due fonti primarie. Il volume è
# il Vss di quelle fonti:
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
# Correzione per la funzione renale (scelta del servizio): relazione continua di
# Dvorchik B, et al. Antimicrob Agents Chemother 2004;48:2799-2807 (popPK su 282 soggetti,
# Tabella 3): CL = 0,807 + 0,0514·(CrCl − 91,2)/10 L/h nel maschio a 37,2 °C, 0,269 L/h in
# dialisi. Estrapolata a CrCl 0 dà 0,338 L/h, cioè una quota non renale del 42% (escrezione
# urinaria immodificata 50–55%). Si applica come fattore moltiplicativo alla CL pediatrica
# di Wei, come già si fa per la ciprofloxacina con la quota renale di Forrest:
#   f(eGFR) = CL(eGFR)/CL(atteso per l'età), limitato a 1
#   dialisi: f = 0,269/CL(atteso)
# Il riferimento è l'eGFR fisiologico dell'età (Rhodin 2009, renal.egfr_atteso_eta), non un
# valore fisso: i modelli pediatrici sono costruiti su bambini con funzione renale normale per
# la loro età, e nel lattante quella è fisiologicamente bassa (circa 30 mL/min/1,73 m² a termine,
# 70 a 6 mesi, 90 a 1 anno). Con un riferimento fisso di 100 la correzione taglierebbe la
# clearance dei lattanti anche con creatinina normale.
# I rapporti di AUC della Tabella 4 di Ye L, et al. Front Pharmacol 2022;13:838599 non sono
# usati: nelle fasce moderata, grave ed ESRD vengono da simulazioni a q48h e a parità di
# clearance l'AUC24 a q48h è più bassa, quindi sottostimano la riduzione di clearance dal 10
# al 24%. Di Ye vale la Tabella 6 (regimi consigliati: stessi mg/kg a q48h, dose ridotta solo
# in ESRD sotto i 7 anni).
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
        note.append("Errore residuo assunto (0,12 su scala logaritmica, circa 12%): gli studi pediatrici usati per il "
                    "modello non lo pubblicano.")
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
#   con il ME ± SD −0,01 ± 0,3 µg/mL della Figura 6.
#   La scala è quella naturale, quindi errore='lineare'.
#   Vp: si usa 1,05 L/kg al posto dello 0,51 stampato (scelta del servizio).
#   È una correzione dedotta, non un'errata corrige degli autori. Con 0,51 i parametri medi
#   a 70 kg danno t1/2β 3,7 h e Vβ 1,31 L/kg contro 6,5 h e 2,0 L/kg della stessa tabella;
#   con 1,05 danno 5,9 h e 2,05 L/kg. La Tabella 3 (V1 46 L, Vss 121 L, 29 pazienti) porta
#   a 1,07 L/kg. Anche il campo pubblicato di Vp (0,2–2,0 L/kg) con CV 33% è compatibile
#   con una media di 1,05 (massimo a 2,7 SD) e non di 0,51 (massimo a 8,9 SD).
# Pediatria: Rajagopalan P, Gastonguay MR. J Clin Pharmacol 2003;43:698-710
#   (150 pazienti 0,27–16,9 anni): CL = 30,3·(WT/70)^0,75·(1+0,045·(età−2,5)),
#   Vc = 56,7·(WT/70), Vp = 89,8·(WT/70), Q = 37,5·(WT/70)^0,75.
#   IIV ed errore residuo dalla Tabella II, vedi RAJAGOPALAN.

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

# Tabella II del modello finale. Il paper pubblica VARIANZE:
# ω² CL 0,0901, VC 0,120, VP 0,0963, Q 0,165, da cui le SD su scala log qui sotto
# (IIV esponenziale); σ² proporzionale 0,0711 per la via endovenosa (0,166 per l'orale) e
# σ² additivo 0,00169, da cui 0,2666 e 0,0411 nell'errore combinato Cij = Ĉij(1+εp) + εa.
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
        note.append("Variabilità individuale dalla Tabella II dell'articolo; le correlazioni fra parametri che "
                    "l'articolo pubblica non sono modellate.")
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
        # errore residuo proporzionale su scala lineare (Monolix "proportional", b = 0,327):
        # con l'errore esponenziale il modello non converge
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
# Modello Mariani v1 (2 cmt, nlmixr2): l'app non lo propone. Serve ai casi B* della regressione
# contro mapbayr, che provano il motore a 2 compartimenti con l'errore su scala log.
DALBA_MODELLI_RITIRATI = {
    'Mariani — pediatrico, allometrico (Gaslini)': {
        'CL': 0.0305, 'V1': 4.81, 'Q': 0.0081, 'V2': 4.81, 'allometria': True,
        'omega': {'CL': 0.198}, 'sigma': 0.375,
        'nome': "Modello Mariani v1 (IRCCS Gaslini, 2 cmt; solo per i casi di prova)",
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

# Soglie di default (PIGATO TDM, §4.4; tdm_targets.json)
AMINO_SOGLIE = {
    # valle: finestra libera per il ridosaggio (PIGATO TDM §4.4); picco: intervallo pratico
    # pediatrico da tdm_targets.json (genta/tobra 15–20 mg/L; amikacina 20–50 mg/L)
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
    # Regola degli autori (Tabella 2 e nota): una creatinina misurata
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


# ============================================================
# TETTO DI DOSE
# ============================================================
# Dose massima che la TDM bayesiana può proporre, per farmaco ed età. Sono le dosi più alte delle
# schede PIGATO (scelta di Marcello del 29/12/2026): oltre, la decisione resta al clinico e non esce
# da un calcolo. Il referto dichiara sempre il tetto e, quando limita la proposta, dice che il target
# richiederebbe di più.
#   mgkg_dose: mg/kg per dose; mgkg_die: mg/kg per 24 h; mg_dose e mg_die: limiti assoluti.
# Si applicano tutti; vale il più basso.
TETTI = {
    'Daptomicina': [
        (60, {'mgkg_dose': 12.0, 'mgkg_die': 12.0},
         "6 mg/kg ogni 12 h sotto i 2 mesi (UpToDate/Lexidrug, daptomicina pediatrica)"),
        (365, {'mgkg_dose': 14.0, 'mgkg_die': 14.0},
         "estremo alto dell'intervallo 6–14 mg/kg oltre i 2 mesi (UpToDate/Lexidrug)"),
        (4380, {'mgkg_dose': 12.0, 'mgkg_die': 12.0},
         "12 mg/kg nella batteriemia da S. aureus sotto i 7 anni (FDA, SmPC) e fino a 10–12 da "
         "modelli PK a 7–11 anni (UpToDate/Lexidrug)"),
        (6570, {'mgkg_dose': 12.0, 'mgkg_die': 12.0},
         "12 mg/kg dai 12 anni (scelta del servizio): la scheda tecnica si ferma a 7 e i modelli PK "
         "arrivano a 8–10 (UpToDate/Lexidrug), ma contro l'enterococco resistente alla vancomicina "
         "l'adulto giova di dosi sopra i 10 mg/kg (Britt 2017) e la simulazione pediatrica ne chiede "
         "10–14 a questa età (Olney 2024). Nessun dato pediatrico di esposizione misurata"),
        (None, {'mgkg_dose': 12.0, 'mgkg_die': 12.0},
         "10 mg/kg nella batteriemia da MRSA e fino a 12 nelle infezioni gravi, enterococco "
         "compreso (UpToDate/Lexidrug)"),
    ],
    'Ciprofloxacina': [
        (6570, {'mgkg_dose': 10.0, 'mgkg_die': 30.0, 'mg_dose': 400.0, 'mg_die': 1200.0},
         "10 mg/kg ogni 8 h, non oltre 400 mg per dose e 1,2 g al giorno (Red Book 2024-2027, "
         "Tabella 4.3)"),
        (None, {'mg_dose': 400.0, 'mg_die': 1200.0},
         "400 mg ogni 8 h (Farmacotherapeutisch Kompas; IDSA AMR 2026)"),
    ],
    'Gentamicina': [
        (6570, {'mgkg_dose': 7.5}, "7,5 mg/kg ogni 24 h (Red Book 2024-2027, Tabella 4.3)"),
        (None, {'mgkg_dose': 7.0}, "7 mg/kg ogni 24 h (Farmacotherapeutisch Kompas)"),
    ],
    'Tobramicina': [
        (730, {'mgkg_dose': 9.5}, "9,5 mg/kg ogni 24 h sotto i 2 anni (UpToDate/Lexidrug)"),
        (2920, {'mgkg_dose': 8.5}, "8,5 mg/kg ogni 24 h da 2 a 7 anni (UpToDate/Lexidrug)"),
        (6570, {'mgkg_dose': 7.0}, "7 mg/kg ogni 24 h dagli 8 anni (UpToDate/Lexidrug)"),
        (None, {'mgkg_dose': 6.0}, "6 mg/kg ogni 24 h (Farmacotherapeutisch Kompas)"),
    ],
    'Amikacina': [
        (6570, {'mgkg_dose': 30.0, 'mg_die': 1500.0},
         "30 mg/kg ogni 24 h, non oltre 1,5 g al giorno (schede PIGATO: Viscoli 1991, EORTC 1993; "
         "Kinderformularium)"),
        (None, {'mgkg_dose': 15.0, 'mg_die': 1500.0},
         "15 mg/kg ogni 24 h, non oltre 1,5 g al giorno (Farmacotherapeutisch Kompas)"),
    ],
    'Ceftriaxone': [
        (28, {'mgkg_die': 50.0},
         "50 mg/kg ogni 24 h nel neonato, anche nella meningite (schede PIGATO)"),
        (6570, {'mgkg_die': 100.0, 'mg_die': 4000.0},
         "100 mg/kg al giorno, fino a 4 g al giorno nella meningite e nell'endocardite "
         "(schede PIGATO)"),
        (None, {'mg_die': 4000.0},
         "2 g al giorno, fino a 4 g nella meningite e nell'endocardite (schede PIGATO)"),
    ],
    'Vancomicina': [
        (28, {'mgkg_die': 60.0},
         "15 mg/kg ogni 6 h nel neonato a PMA ≥ 45 settimane (schede PIGATO)"),
        (90, {'mgkg_die': 60.0},
         "15 mg/kg ogni 6 h (schede PIGATO: la dose pediatrica parte da 3 mesi)"),
        (4380, {'mgkg_die': 80.0},
         "20 mg/kg ogni 6 h da 3 mesi a 12 anni (schede PIGATO)"),
        (6570, {'mgkg_die': 70.0, 'mg_die': 3600.0},
         "17,5 mg/kg ogni 6 h dai 12 anni, dose iniziale non oltre 3,6 g al giorno (schede PIGATO)"),
        (None, {'mgkg_die': 45.0},
         "15 mg/kg ogni 8 h, oppure 40–45 mg/kg al giorno in infusione continua (schede PIGATO)"),
    ],
    'Meropenem': [
        (6570, {'mgkg_die': 120.0, 'mg_dose': 2000.0, 'mg_die': 6000.0},
         "40 mg/kg ogni 8 h nella meningite, non oltre 2 g per dose e 6 g al giorno (schede PIGATO)"),
        (None, {'mg_die': 6000.0}, "2 g ogni 8 h (schede PIGATO)"),
    ],
    'Piperacillina-tazobactam': [
        (28, {'mgkg_die': 480.0},
         "piperacillina 80 mg/kg ogni 4 h oltre le 35 settimane di PMA (schede PIGATO)"),
        (6570, {'mgkg_die': 400.0, 'mg_dose': 4000.0, 'mg_die': 16000.0},
         "piperacillina 100 mg/kg ogni 6 h, non oltre 4 g per dose e 16 g al giorno (schede PIGATO)"),
        (None, {'mg_die': 16000.0}, "piperacillina 4 g ogni 6 h (schede PIGATO)"),
    ],
    'Ceftazidima': [
        (28, {'mgkg_die': 150.0}, "50 mg/kg per dose, non oltre 150 mg/kg al giorno (schede PIGATO)"),
        (6570, {'mgkg_die': 300.0, 'mg_die': 12000.0},
         "100 mg/kg ogni 8 h, non oltre 12 g al giorno (schede PIGATO)"),
        (None, {'mg_die': 9000.0},
         "fino a 9 g al giorno in infusione continua con funzione renale normale (schede PIGATO)"),
    ],
    'Cefepime': [
        (28, {'mgkg_die': 120.0}, "40 mg/kg ogni 8 h nel neonato (schede PIGATO)"),
        (6570, {'mgkg_die': 150.0, 'mg_die': 6000.0},
         "50 mg/kg ogni 8 h, non oltre 6 g al giorno (schede PIGATO)"),
        (None, {'mg_die': 6000.0}, "2 g ogni 8 h (schede PIGATO)"),
    ],
    'Ampicillina': [
        (28, {'mgkg_die': 400.0},
         "100 mg/kg ogni 6 h nella meningite, non oltre 400 mg/kg al giorno (schede PIGATO)"),
        (6570, {'mgkg_die': 400.0, 'mg_die': 12000.0},
         "50–67 mg/kg ogni 4 h nella meningite e nell'endocardite, non oltre 12 g al giorno "
         "(schede PIGATO)"),
        (None, {'mg_die': 12000.0}, "2 g ogni 4 h (schede PIGATO)"),
    ],
    'Ampicillina-sulbactam': [
        (28, {'mgkg_die': 300.0},
         "ampicillina 100 mg/kg ogni 8 h nell'Acinetobacter resistente (schede PIGATO)"),
        (6570, {'mgkg_die': 400.0, 'mg_dose': 2000.0, 'mg_die': 12000.0},
         "ampicillina 400 mg/kg al giorno nei Gram-negativi resistenti, non oltre 2 g per dose e "
         "12 g al giorno (schede PIGATO)"),
        (None, {'mg_die': 18000.0},
         "ampicillina 18 g al giorno: 9 g della combinazione ogni 8 h nell'Acinetobacter resistente "
         "(schede PIGATO)"),
    ],
    'Ceftazidima-avibactam': [
        (28, {'mgkg_die': 90.0}, "ceftazidima 30 mg/kg ogni 8 h (schede PIGATO)"),
        (6570, {'mgkg_die': 150.0, 'mg_dose': 2000.0},
         "ceftazidima 50 mg/kg ogni 8 h, non oltre 2 g per dose (schede PIGATO)"),
        (None, {'mg_die': 6000.0}, "ceftazidima 2 g ogni 8 h (schede PIGATO)"),
    ],
    'Meropenem-vaborbactam': [
        (6570, {'mgkg_die': 120.0, 'mg_dose': 2000.0},
         "meropenem 40 mg/kg ogni 8 h, non oltre 2 g per dose (schede PIGATO)"),
        (None, {'mg_die': 6000.0}, "meropenem 2 g ogni 8 h (schede PIGATO)"),
    ],
    'Cefiderocol': [
        (28, {'mgkg_die': 120.0}, "40 mg/kg ogni 8 h dalle 32 settimane di EG (schede PIGATO)"),
        (6570, {'mgkg_die': 180.0, 'mg_dose': 2000.0},
         "60 mg/kg ogni 8 h, non oltre 2 g per dose (schede PIGATO)"),
        (None, {'mg_die': 8000.0},
         "2 g ogni 6 h con clearance della creatinina ≥ 120 mL/min (schede PIGATO)"),
    ],
    'Ceftobiprolo': [
        (90, {'mgkg_die': 30.0}, "15 mg/kg ogni 12 h nel neonato a termine (schede PIGATO)"),
        (6570, {'mgkg_die': 45.0, 'mg_dose': 500.0},
         "15 mg/kg ogni 8 h, non oltre 500 mg per dose (schede PIGATO)"),
        (None, {'mg_die': 2000.0},
         "500 mg ogni 6 h nei primi 8 giorni della batteriemia da S. aureus (schede PIGATO)"),
    ],
    'Ceftarolina': [
        (60, {'mgkg_die': 18.0}, "6 mg/kg ogni 8 h sotto i 2 mesi (schede PIGATO)"),
        (6570, {'mgkg_die': 45.0, 'mg_dose': 600.0, 'mg_die': 1800.0},
         "15 mg/kg ogni 8 h nell'osteomielite, non oltre 600 mg per dose e 1,8 g al giorno "
         "(schede PIGATO)"),
        (None, {'mg_die': 1800.0}, "600 mg ogni 8 h (schede PIGATO)"),
    ],
    'Ceftolozano-tazobactam': [
        (28, {'mgkg_die': 60.0}, "ceftolozano 20 mg/kg ogni 8 h dalle 32 settimane di EG (schede PIGATO)"),
        (6570, {'mgkg_die': 150.0, 'mg_dose': 2000.0},
         "ceftolozano 50 mg/kg ogni 8 h, non oltre 2 g per dose (schede PIGATO)"),
        (None, {'mg_die': 6000.0}, "ceftolozano 2 g ogni 8 h (schede PIGATO)"),
    ],
    'Cefazolina': [
        (28, {'mgkg_die': 150.0}, "50 mg/kg ogni 8 h oltre gli 8 giorni di vita (schede PIGATO)"),
        (6570, {'mgkg_die': 150.0, 'mg_die': 12000.0},
         "50 mg/kg ogni 8 h nelle infezioni osteoarticolari, non oltre 12 g al giorno (schede PIGATO)"),
        (None, {'mg_die': 6000.0},
         "1 g ogni 4 h nell'endocardite, oppure 6 g al giorno in infusione continua (schede PIGATO)"),
    ],
    'Oxacillina': [
        (60, {'mgkg_die': 300.0}, "75 mg/kg ogni 6 h nella meningite a 29–60 giorni (schede PIGATO)"),
        (6570, {'mgkg_die': 200.0, 'mg_die': 12000.0},
         "50 mg/kg ogni 6 h, non oltre 12 g al giorno (schede PIGATO)"),
        (None, {'mg_die': 12000.0}, "2 g ogni 4 h nella batteriemia (schede PIGATO)"),
    ],
    'Linezolid': [
        (28, {'mgkg_die': 36.0, 'mg_die': 600.0},
         "12 mg/kg ogni 8 h, non oltre 600 mg al giorno (schede PIGATO)"),
        (6570, {'mgkg_die': 30.0, 'mg_die': 1200.0},
         "10 mg/kg ogni 8 h fino a 11 anni, non oltre 1200 mg al giorno (schede PIGATO)"),
        (None, {'mg_die': 1200.0}, "600 mg ogni 12 h (schede PIGATO)"),
    ],
    'Levofloxacina': [
        (28, {'mgkg_die': 30.0}, "10 mg/kg ogni 8 h, solo per l'antrace (schede PIGATO)"),
        (6570, {'mgkg_die': 20.0, 'mg_dose': 500.0, 'mg_die': 1000.0},
         "10 mg/kg ogni 12 h, non oltre 500 mg per dose e 1 g al giorno (schede PIGATO)"),
        (None, {'mg_die': 1000.0}, "500 mg ogni 12 h (schede PIGATO)"),
    ],
    'Teicoplanina': [
        (60, {'mgkg_die': 16.0}, "carico 16 mg/kg nel neonato (schede PIGATO)"),
        (6570, {'mgkg_die': 24.0}, "carico 12 mg/kg ogni 12 h dai 12 anni (schede PIGATO)"),
        (None, {'mgkg_die': 24.0}, "carico 12 mg/kg ogni 12 h (schede PIGATO)"),
    ],
    'Fosfomicina': [
        (28, {'mgkg_die': 200.0}, "200 mg/kg al giorno a 40–44 settimane di PMA (schede PIGATO)"),
        (6570, {'mgkg_die': 400.0, 'mg_dose': 8000.0, 'mg_die': 24000.0},
         "400 mg/kg al giorno, non oltre 8 g per dose e 24 g al giorno (schede PIGATO)"),
        (None, {'mg_dose': 8000.0, 'mg_die': 24000.0},
         "16–24 g al giorno nella meningite, non oltre 8 g per dose (schede PIGATO)"),
    ],
    'Colistimetato': [
        (28, {'mgkg_die': 0.075}, "75.000 UI/kg al giorno nel pretermine (schede PIGATO)"),
        (6570, {'mgkg_die': 0.21, 'mg_die': 12.0},
         "70.000 UI/kg ogni 8 h sotto i 40 kg, non oltre 12 MUI al giorno (schede PIGATO)"),
        (None, {'mg_die': 12.0},
         "fino a 12 MUI al giorno con buona funzione renale, esperienza limitata (schede PIGATO)"),
    ],
    'Cotrimossazolo': [
        (28, {'mgkg_die': 12.0},
         "trimetoprim 3 mg/kg ogni 6 h oltre le 4 settimane (schede PIGATO: controindicato prima)"),
        (6570, {'mgkg_die': 20.0},
         "trimetoprim 5 mg/kg ogni 6 h nella polmonite da Pneumocystis, senza dose massima "
         "(schede PIGATO)"),
        (None, {'mgkg_die': 20.0},
         "trimetoprim 20 mg/kg al giorno nella polmonite da Pneumocystis (schede PIGATO)"),
    ],
    'Fluconazolo': [
        (28, {'mgkg_die': 25.0}, "carico 25 mg/kg il primo giorno (schede PIGATO)"),
        (6570, {'mgkg_die': 25.0, 'mg_die': 1600.0},
         "carico 25 mg/kg, e fino a 20 mg/kg al giorno nei casi eccezionali dai 12 anni, non oltre "
         "1600 mg (schede PIGATO)"),
        (None, {'mg_die': 800.0},
         "800 mg al giorno nella criptococcosi meningea e come carico (schede PIGATO)"),
    ],
    'Voriconazolo': [
        (6570, {'mgkg_die': 18.0},
         "9 mg/kg ogni 12 h nelle prime 24 h sotto i 15 anni (schede PIGATO)"),
        (None, {'mgkg_die': 12.0, 'mg_die': 800.0},
         "carico 6 mg/kg ogni 12 h per via endovenosa, 400 mg ogni 12 h per bocca (schede PIGATO)"),
    ],
    'Posaconazolo': [
        (6570, {'mgkg_die': 24.0, 'mg_die': 800.0},
         "24 mg/kg al giorno con la sospensione, non oltre 800 mg (schede PIGATO, uso off-label)"),
        (None, {'mg_die': 800.0}, "400 mg ogni 12 h con la sospensione (schede PIGATO)"),
    ],
    'Isavuconazolo': [
        (6570, {'mgkg_die': 24.0, 'mg_die': 600.0},
         "isavuconazolo 8 mg/kg ogni 8 h come carico sotto i 3 anni, non oltre 200 mg per dose "
         "(schede PIGATO)"),
        (None, {'mg_die': 600.0}, "200 mg ogni 8 h come carico (schede PIGATO)"),
    ],
    'Ganciclovir': [
        (28, {'mgkg_die': 32.0},
         "valganciclovir 16 mg/kg ogni 12 h per bocca nel CMV congenito; ganciclovir endovena "
         "6 mg/kg ogni 12 h (schede PIGATO)"),
        (6570, {'mgkg_die': 32.0, 'mg_die': 1800.0},
         "valganciclovir 16 mg/kg ogni 12 h per bocca; ganciclovir endovena fino a 12,5 mg/kg ogni "
         "12 h con clearance renale elevata (schede PIGATO)"),
        (None, {'mg_die': 1800.0},
         "valganciclovir 900 mg ogni 12 h nell'induzione; ganciclovir endovena 5 mg/kg ogni 12 h "
         "(schede PIGATO)"),
    ],
    'Aciclovir': [
        (4380, {'mgkg_die': 60.0},
         "20 mg/kg ogni 8 h nell'infezione neonatale da herpes simplex; 500 mg/m² ogni 8 h nella "
         "varicella dell'immunocompromesso (schede PIGATO)"),
        (None, {'mgkg_die': 30.0},
         "10 mg/kg ogni 8 h nell'encefalite erpetica dai 12 anni (schede PIGATO)"),
    ],
    'Aztreonam-avibactam': [
        (6570, {}, ""),
        (None, {'mg_die': 6000.0}, "aztreonam 1,5 g ogni 6 h (schede PIGATO)"),
    ],
    'Dalbavancina': [
        (2190, {'mgkg_dose': 22.5, 'mg_dose': 1500.0},
         "22,5 mg/kg sotto i 6 anni, non oltre 1500 mg (Red Book 2024-2027, Tabella 4.3)"),
        (6570, {'mgkg_dose': 18.0, 'mg_dose': 1500.0},
         "18 mg/kg dai 6 anni, non oltre 1500 mg (Red Book 2024-2027, Tabella 4.3)"),
        (None, {'mg_dose': 1500.0}, "1500 mg in dose unica (SmPC Xydalba; Farmacotherapeutisch Kompas)"),
    ],
}
# Fibrosi cistica: gli aminoglicosidi si dosano più alti. Scelta di Marcello del 29/12/2026 per la
# tobramicina (10 mg/kg ogni 24 h, non oltre 600 mg per dose); l'amikacina viene dalle schede.
TETTI_FIBROSI = {
    'Tobramicina': ({'mgkg_dose': 10.0, 'mg_dose': 600.0},
                    "fibrosi cistica: 10 mg/kg ogni 24 h, non oltre 600 mg per dose (scelta del servizio)"),
    'Amikacina': ({'mgkg_dose': 40.0, 'mg_die': 1500.0},
                  "fibrosi cistica: 40 mg/kg ogni 24 h (schede PIGATO), non oltre 1,5 g al giorno"),
    'Piperacillina-tazobactam': ({'mgkg_die': 600.0, 'mg_die': 24000.0},
                                 "fibrosi cistica: piperacillina 100 mg/kg ogni 4 h (600 mg/kg al "
                                 "giorno), non oltre 24 g al giorno (schede PIGATO)"),
}
# Al Gaslini gli aminoglicosidi si somministrano ogni 24 ore (scelta del servizio, 29/12/2026):
# gli intervalli più lunghi della tabella servono solo quando la valle non scende in tempo.
AMINO_INTERVALLO = 24


# Azoli: il tetto è la dose delle schede, ma il TDM chiede regolarmente di più. Gatti M, et al.
# Crit Care 2022;26:178 (tab. 1) non pubblica dosi massime: dà solo l'aumento guidato dalla valle,
# che per voriconazolo e posaconazolo passa per l'accorciamento dell'intervallo, cioè fino al doppio
# della dose giornaliera. Il referto lo scrive accanto all'avviso di uscita dalla scheda tecnica.
AZOLI_OLTRE = {
    'Fluconazolo': "Il TDM può chiedere una dose più alta: +25% con valle sotto 10 mg/L "
                   "(Gatti 2022, Crit Care 26:178, tab. 1)",
    'Voriconazolo': "Il TDM può chiedere una dose più alta: con valle sotto 1 mg/L si passa a ogni 6–8 h, "
                    "cioè fino al doppio della dose giornaliera (Gatti 2022, Crit Care 26:178, tab. 1)",
    'Posaconazolo': "Il TDM può chiedere una dose più alta: con valle sotto 1 mg/L si passa a ogni 12 h, "
                    "cioè il doppio della dose giornaliera (Gatti 2022, Crit Care 26:178, tab. 1)",
    'Isavuconazolo': "Il TDM può chiedere una dose più alta: +25–50% con valle sotto 1 mg/L "
                     "(Gatti 2022, Crit Care 26:178, tab. 1)",
}


# Nelle associazioni il tetto, come la dose delle schede, è riferito a un solo componente: il
# referto lo scrive accanto al campo della dose, perché il numero inserito sia lo stesso.
TETTI_COMPONENTE = {
    'piperacillin-tazobactam': "piperacillina",
    'ampicillin-sulbactam': "ampicillina",
    'avibactam-ceftazidime': "ceftazidima",
    'meropenem-vaborbactam': "meropenem",
    'ceftolozane-tazobactam': "ceftolozano",
    'avibactam-aztreonam': "aztreonam",
    'sulfamethoxazole-trimethoprim': "trimetoprim",
}


# Nomi dei farmaci nel referto di consulenza (tdm_targets.json) che hanno un tetto
TETTI_ID = {'daptomycin': 'Daptomicina', 'ciprofloxacin': 'Ciprofloxacina', 'gentamicin': 'Gentamicina',
            'tobramycin': 'Tobramicina', 'amikacin': 'Amikacina', 'dalbavancin': 'Dalbavancina',
            'ceftriaxone': 'Ceftriaxone', 'vancomycin': 'Vancomicina', 'meropenem': 'Meropenem',
            'piperacillin-tazobactam': 'Piperacillina-tazobactam', 'ceftazidime': 'Ceftazidima',
            'cefepime': 'Cefepime', 'ampicillin': 'Ampicillina',
            'ampicillin-sulbactam': 'Ampicillina-sulbactam',
            'avibactam-ceftazidime': 'Ceftazidima-avibactam',
            'meropenem-vaborbactam': 'Meropenem-vaborbactam', 'cefiderocol': 'Cefiderocol',
            'ceftobiprole': 'Ceftobiprolo', 'ceftaroline': 'Ceftarolina',
            'ceftolozane-tazobactam': 'Ceftolozano-tazobactam', 'cefazolin': 'Cefazolina',
            'oxacillin': 'Oxacillina', 'linezolid': 'Linezolid', 'levofloxacin': 'Levofloxacina',
            'teicoplanin': 'Teicoplanina', 'fosfomycin': 'Fosfomicina', 'colistin': 'Colistimetato',
            'sulfamethoxazole-trimethoprim': 'Cotrimossazolo', 'fluconazole': 'Fluconazolo',
            'voriconazole': 'Voriconazolo', 'posaconazole': 'Posaconazolo',
            'isavuconazole': 'Isavuconazolo', 'ganciclovir-ganciclovir': 'Ganciclovir',
            'aciclovir': 'Aciclovir', 'avibactam-aztreonam': 'Aztreonam-avibactam'}


def tetto_dose(farmaco, gg, peso, tau=24.0, fibrosi_cistica=False):
    """
    Dose massima proponibile (mg per somministrazione) e testo della fonte, o (None, "").

    `farmaco` è il nome italiano della TDM bayesiana o l'identificativo del referto di consulenza.
    I limiti per 24 h sono riportati all'intervallo in uso: a intervalli più lunghi di 24 h vale il
    limite per dose, perché negli schemi a intervallo esteso la dose per somministrazione non cambia.
    Senza peso restano solo i limiti assoluti.
    """
    nome = TETTI_ID.get(farmaco, farmaco)
    bande = TETTI.get(nome)
    if not bande:
        return None, ""
    for limite_gg, lim, fonte in bande:
        if limite_gg is None or gg < limite_gg:
            break
    if fibrosi_cistica and nome in TETTI_FIBROSI and gg < 6570:
        lim, fonte = TETTI_FIBROSI[nome]
    q = max(float(tau), 1e-6) / 24.0
    candidati = [lim[k] * peso for k in ('mgkg_dose',) if k in lim and peso]
    candidati += [lim[k] * peso * q for k in ('mgkg_die',) if k in lim and peso]
    candidati += [lim[k] for k in ('mg_dose',) if k in lim]
    candidati += [lim[k] * q for k in ('mg_die',) if k in lim]
    if not candidati:
        return None, ""
    return min(candidati), fonte


def tetto_dose_die(farmaco, gg, peso, tau=24.0, fibrosi_cistica=False):
    """Dose massima proponibile per 24 ore, allo stesso intervallo, e testo della fonte."""
    mg, fonte = tetto_dose(farmaco, gg, peso, tau, fibrosi_cistica)
    if mg is None:
        return None, fonte
    return mg * 24.0 / max(float(tau), 1e-6), fonte


# ============================================================
# CEFTRIAXONE
# ============================================================

# Hartman SJF, et al. Clin Pharmacokinet 2021;60(10):1361-1372 (PMC8505376), Tabella 2.
# 45 bambini in terapia intensiva, 0,08–16,67 anni, peso 3,8–75 kg (mediana 14), 205
# concentrazioni totali e 43 libere, dose 100 mg/kg/die in 30 minuti. Esclusi ECMO e terapia
# sostitutiva renale.
# Due compartimenti stimati sulla concentrazione TOTALE:
#   CL = 0,708 × (peso/14)^0,67 × (eGFR/85,22)^0,575 L/h
#   V1 = 2,8 × (peso/14)^1,28 L;  Q = 1,77 L/h;  V2 = 2,9 L
# Q e V2 non sono scalati sul peso: la tabella non dà alcuna equazione per loro, e la somma
# V1(14 kg) + V2 = 5,7 L riproduce lo 0,407 L/kg di Vd totale che la discussione riporta.
# IIV ed errore residuo sono VARIANZE, non SD, per due prove indipendenti:
#   1. la tabella pubblica una matrice a blocco CL–V1 con elemento fuori diagonale 0,178; con
#      0,135 e 0,427 letti come SD la matrice non è definita positiva (determinante negativo),
#      quindi i due valori in diagonale sono varianze e lo 0,178 è una covarianza
#      (correlazione 0,74);
#   2. la PTA pubblicata nella Figura 3 si riproduce solo con le varianze (vedi verifica/cef).
# Quindi omega = √0,135 = 0,367 su CL e √0,427 = 0,653 su V1; errore proporzionale su scala
# lineare con SD √0,0596 = 0,244.
# Il legame proteico del modello (Bmax 223 × (albumina/27), Kd 30,3 mg/L) non entra nella
# stima, che è tutta sulla totale: serve solo a ricavare la libera dalla totale. L'app usa per
# quello la sua unica equazione, quella di Tang 2026 in rules.LEGAME, che è validata su 176
# coppie totale/libera pediatriche; quella di Hartman è stimata su 43 sole valli e gli autori
# stessi la dichiarano imprecisa.
HARTMAN_CEF = {
    'CL': 0.708, 'peso_ref': 14.0, 'peso_exp': 0.67,
    'egfr_ref': 85.22, 'egfr_exp': 0.575,
    'V1': 2.8, 'V1_exp': 1.28, 'Q': 1.77, 'V2': 2.9,
    'alb_ref': 27.0,
    'omega': {'CL': 0.135 ** 0.5, 'V1': 0.427 ** 0.5, 'Q': 0.0, 'V2': 0.0},
    'sigma_var': 0.0596, 'sigma_prop': 0.0596 ** 0.5,
    'eta_min': 0.08, 'eta_max': 16.67, 'peso_min': 3.8, 'peso_max': 75.0,
}


def prior_ceftriaxone(sesso, gg, peso, altezza, crea, crrt, Sc, Qef, egfr=None, **_):
    """Prior di popolazione del ceftriaxone (Hartman 2021). Stima sulla concentrazione totale."""
    h = HARTMAN_CEF
    eta = gg / 365.25
    note = []
    fuori = False

    eg_ckid = renal.schwartz_ckid_2012(altezza, crea)
    eg = eg_ckid or egfr or h['egfr_ref']
    fw = peso / h['peso_ref']
    par = {'CL': h['CL'] * fw ** h['peso_exp'] * (eg / h['egfr_ref']) ** h['egfr_exp'],
           'V1': h['V1'] * fw ** h['V1_exp'], 'Q': h['Q'], 'V2': h['V2']}

    if eg_ckid:
        note.append("eGFR ricalcolato con l'equazione di Schwartz 2012 sulla sola creatinina "
                    f"(42,3 × (altezza in metri/creatinina)^0,79 = {eg:.0f} mL/min/1,73 m²), quella usata da "
                    "Hartman: il modello è costruito su quella scala, non su quella della formula bedside "
                    "del 2009 che l'app usa altrove.")
    elif egfr:
        note.append("Altezza o creatinina mancanti: usato l'eGFR calcolato dall'app, che viene da una formula "
                    "diversa da quella di Hartman (Schwartz 2012 sulla sola creatinina). Assunzione dichiarata.")
    else:
        note.append("eGFR non disponibile: usato il valore di riferimento del modello (85,22 mL/min/1,73 m²), "
                    "che è la mediana della sua popolazione di bambini critici, non un valore normale.")

    note.append("Q e V2 non sono scalati sul peso, come nel modello pubblicato: la Tabella 2 non dà "
                "un'equazione per i due parametri e la somma V1 + V2 a 14 kg riproduce il volume di "
                "distribuzione totale che gli autori riportano. Nel bambino molto piccolo il volume "
                "periferico resta quindi quello del paziente tipo.")
    note.append("Variabilità individuale stimata su CL e V1; la correlazione fra le due che l'articolo "
                "pubblica (0,74, dalla matrice a blocco) non è modellata.")
    note.append("Il modello è stimato sulla concentrazione totale, che è quella che il laboratorio dosa. "
                "La libera è ricavata dalla totale con l'equazione di legame saturabile dell'app "
                "(Tang 2026), non con quella interna al modello di Hartman (Bmax 223 × albumina/27, "
                "Kd 30,3): quest'ultima è stimata su 43 sole valli e gli autori la dichiarano imprecisa. "
                "Di conseguenza la copertura calcolata qui è più bassa di quella stampata nell'articolo "
                "(a MIC 2 mg/L, 41% contro 61% con 100 mg/kg/die).")

    if eta > h['eta_max']:
        fuori = True
        note.append(f"Età oltre la popolazione del modello (fino a {h['eta_max']:.1f} anni).")
    elif eta < h['eta_min']:
        fuori = True
        note.append("Età sotto la popolazione del modello (il più piccolo aveva 29 giorni).")
    if peso > h['peso_max']:
        fuori = True
        note.append(f"Peso oltre il campo osservato (fino a {h['peso_max']:.0f} kg).")
    if eg > 120:
        note.append("Sopra 120 mL/min/1,73 m² la coorte aveva 6 bambini soli, tutti sotto i 23 kg: gli "
                    "autori scrivono di non trarre conclusioni di dose da quell'estrapolazione.")
    if crrt:
        CLEC = Sc * Qef
        par['CL'] += CLEC
        note.append(f"CRRT: CL extracorporea = Sc × Qef = {CLEC:.3f} L/h aggiunta. Hartman esclude dalla "
                    "coorte i bambini in terapia sostitutiva renale, quindi è un'estrapolazione.")

    nome = (f"Hartman SJF, et al. Clin Pharmacokinet 2021;60:1361-1372 [0,08–16,67 anni, terapia "
            f"intensiva; eGFR {eg:.0f} mL/min/1,73 m²]")
    return dict(par=par, omega=dict(h['omega']), sigma_prop=h['sigma_prop'], sigma_add=0.0,
                errore='lineare', t_inf=0.5, nome=nome, note=note, fuori_range=fuori)



# ----------------------------------------------------------------------------------------------
# Clearance e volume attesi dei farmaci del referto di consulenza
#
# Servono a dire se una concentrazione misurata possa venire da quella dose: il referto non ha un
# modello di popolazione, quindi senza questi numeri può solo controllare la coerenza fra due livelli.
# Ogni voce viene dalla scheda tecnica del farmaco (SmPC eMC o USPI DailyMed), con la sezione citata.
# Le trascrizioni verbatim stanno in docs/fonti/pk-attesa-referto.md.
#
#   cl      clearance tipica dell'adulto, L/h/kg (su 70 kg dove la scheda dà il valore assoluto)
#   v       volume di distribuzione tipico, L/kg
#   cl_ped  clearance pediatrica pubblicata, L/h/kg; assente dove la scheda non la dà, e allora si
#           scala quella dell'adulto con l'allometria
#   fonte   scheda e sezione
#   calcolo cosa è stato ricavato invece che letto (per la dichiarazione nel referto)
#
# Il componente a cui i numeri si riferiscono è quello su cui è dosata l'associazione, lo stesso del
# tetto di dose (TETTI_COMPONENTE).
PK_ATTESA = {
    'meropenem': {'cl': 0.21, 'v': 0.25, 'cl_ped': 0.35,
                  'fe': 0.7, 'fonte': "SmPC meropenem 1 g (eMC 5067) § 5.2"},
    'meropenem-vaborbactam': {'cl': 0.21, 'v': 0.38, 'cl_ped': 0.35,
                              'fe': 0.7, 'fonte': "USPI VABOMERE (DailyMed e237fd0f) § 12.3, tab. 4",
                              'calcolo': "volume ricavato da clearance ed emivita"},
    'piperacillin-tazobactam': {'cl': 0.24, 'v': 0.243, 'cl_ped': 0.338,
                                'fe': 0.68, 'fonte': "SmPC piperacillina-tazobactam (eMC 8757) § 5.2",
                                'calcolo': "clearance dell'adulto ricavata da volume ed emivita"},
    'ceftazidime': {'cl': 0.099, 'v': 0.27,
                    'fe': 0.85, 'fonte': "USPI ceftazidime (DailyMed 112c5457) § Clinical Pharmacology",
                    'calcolo': "volume ricavato da clearance ed emivita"},
    'avibactam-ceftazidime': {'cl': 0.098, 'v': 0.25,
                              'fe': 0.85, 'fonte': "USPI AVYCAZ (DailyMed d9c2803f) § 12.3, tab. 14"},
    'cefepime': {'cl': 0.103, 'v': 0.26,
                 'fe': 0.85, 'fonte': "USPI cefepime (DailyMed de477f37) § 12.3, tab. 7"},
    'cefazolin': {'cl': 0.051, 'v': 0.13,
                  'fe': 0.75, 'fonte': "USPI cefazolin (DailyMed 197d5702) § Clinical Pharmacology",
                  'calcolo': "clearance dalla Css in infusione costante, volume da clearance ed emivita"},
    'ceftaroline': {'cl': 0.137, 'v': 0.29,
                    'fonte': "USPI Teflaro (DailyMed 3ecde48b) § 12.3, tab. 8"},
    'ceftobiprole': {'cl': 0.071, 'v': 0.257,
                     'fe': 0.83, 'fonte': "USPI ZEVTERA (DailyMed 2bd685df) § 12.3, tab. 11"},
    'ceftolozane-tazobactam': {'cl': 0.077, 'v': 0.19,
                               'fonte': "USPI ZERBAXA (DailyMed 70ac1d90) § 12.3, tab. 10",
                               'calcolo': "clearance ricavata dall'AUC allo stato stazionario"},
    'cefiderocol': {'cl': 0.074, 'v': 0.257,
                    'fe': 0.91, 'fonte': "USPI FETROJA (DailyMed 75c0c785) § 12.3, tab. 6"},
    'avibactam-aztreonam': {'cl': 0.146, 'v': 0.306,
                            'fe': 0.7, 'fonte': "USPI EMBLAVEO (DailyMed be1a6c99) § 12.3, tab. 6"},
    'ampicillin': {'cl': 0.15, 'v': 0.22,
                   'fe': 0.8, 'fonte': "USPI UNASYN (DailyMed 155c7ec0) § Clinical Pharmacology",
                   'calcolo': "clearance e volume ricavati da picco ed emivita"},
    'ampicillin-sulbactam': {'cl': 0.15, 'v': 0.22,
                             'fe': 0.8, 'fonte': "USPI UNASYN (DailyMed 155c7ec0) § Clinical Pharmacology",
                             'calcolo': "clearance e volume ricavati da picco ed emivita"},
    'oxacillin': {'cl': 0.23, 'v': 0.17,
                  'fonte': "USPI oxacillin (DailyMed 4972ec74) § Clinical Pharmacology",
                  'calcolo': "clearance e volume ricavati da picco ed emivita"},
    'vancomycin': {'cl': 0.058, 'v': 0.36,
                   'fe': 0.75, 'fonte': "USPI vancomycin (DailyMed 7125a7f5) § Clinical Pharmacology"},
    'teicoplanin': {'cl': 0.0053, 'v': 1.0,
                    'fe': 0.8, 'fonte': "SmPC teicoplanina 200 mg (eMC 102415) § 5.2",
                    'calcolo': "clearance ricavata da volume ed emivita"},
    'linezolid': {'cl': 0.105, 'v': 0.64,
                  'fonte': "USPI linezolid (DailyMed 870c9600) § 12.3, tab. 8"},
    'levofloxacin': {'cl': 0.15, 'v': 1.33,
                     'fonte': "USPI levofloxacin (DailyMed 067e260c) § 12.3, tab. 8"},
    'fosfomycin': {'cl': 0.104, 'v': 0.30,
                   'fe': 0.85, 'fonte': "SmPC Fomicyt 40 mg/ml (eMC 100356) § 5.2",
                   'calcolo': "clearance ricavata da volume ed emivita"},
    'fluconazole': {'cl': 0.016, 'v': 0.6,
                    'fonte': "USPI fluconazole (DailyMed 62bd55be) § Pharmacokinetics, tab. 1",
                    'calcolo': "clearance ricavata dall'AUC"},
    'voriconazole': {'cl': None, 'v': 4.6,
                     'fonte': "USPI voriconazole (DailyMed 4cbac6ad) § 12.3, tab. 12",
                     'calcolo': "clearance non definibile: cinetica non lineare per saturazione del "
                                "metabolismo, l'AUC sale 2,5 volte passando da 3 a 4 mg/kg"},
    'posaconazole': {'cl': 0.097, 'v': 3.3,
                     'fonte': "USPI posaconazole injection (DailyMed 52d9d29e) § 12.3, tab. 19",
                     'calcolo': "volume ricavato da clearance ed emivita"},
    'isavuconazole': {'cl': 0.029, 'v': 6.4,
                      'fonte': "USPI CRESEMBA (DailyMed 8f7f73b8) § 12.3",
                      'calcolo': "clearance ricavata dall'AUC"},
    'ganciclovir-ganciclovir': {'cl': 0.211, 'v': 0.74,
                                'fe': 0.91, 'fonte': "USPI ganciclovir (DailyMed 87afd103) § 12.3"},
    'aciclovir': {'cl': 0.306, 'v': 1.10, 'cl_ped': 0.6,
                  'fe': 0.76, 'fonte': "USPI acyclovir sodium (DailyMed 23a7cf9e) § Pharmacokinetics, tab. 2-3",
                  'calcolo': "volume ricavato da clearance ed emivita; clearance pediatrica dedotta "
                             "dalle concentrazioni equivalenti a dose doppia"},
    'sulfamethoxazole-trimethoprim': {'cl': 0.11, 'v': 1.43,
                                      'fonte': "USPI sulfamethoxazole-trimethoprim (DailyMed ede74118) "
                                               "§ Clinical Pharmacology",
                                      'calcolo': "clearance e volume del trimetoprim ricavati dalla Css"},
    # Colistimetato: profarmaco, e il livello misurato è la colistina formata. La scheda del preparato
    # endovenoso non pubblica la conversione, quindi non c'è un valore atteso difendibile e il
    # controllo non si applica.
    'colistin': {'cl': None, 'v': None,
                 'fonte': "SmPC Colobreathe (eMC 15872) § 5.2, che riguarda la via inalatoria",
                 'calcolo': "nessun valore atteso: profarmaco, conversione in colistina non pubblicata"},
}

# Quanto la concentrazione misurata può allontanarsi da quella attesa prima dell'avviso. Scelta del
# servizio: nelle popPK degli antibiotici la variabilità fra individui della clearance ha CV 30-60%;
# con CV 50% su scala logaritmica tre deviazioni standard valgono un fattore 4, come la soglia a 3
# omega della TDM bayesiana. Per il volume, CV 35% dà un fattore 3.
FATTORE_CL = 4.0
FATTORE_V = 3.0


def pk_attesa(fid, peso, eta_anni=None, egfr=None, egfr_atteso=None, rrt=False):
    """
    Clearance (L/h) e volume (L) attesi per quel farmaco e quel paziente, con la fonte.
    Restituisce (cl, v, fonte, calcolo); cl o v valgono None dove la scheda non permette un valore.
    Sotto i 18 anni si usa la clearance pediatrica pubblicata, dove c'è, altrimenti si scala quella
    dell'adulto con l'allometria (esponente 0,75), assunzione dichiarata nel referto.
    La quota eliminata per via renale, dove la scheda la dichiara, segue il filtrato: senza questa
    correzione la concentrazione di un paziente anurico sembrerebbe impossibile. Con una depurazione
    extrarenale in corso la clearance non è prevedibile e la funzione non dà alcun valore.
    """
    d = PK_ATTESA.get(fid)
    if not d or not peso or rrt:
        return None, None, "", ""
    cl, calcolo = d.get('cl'), d.get('calcolo', "")
    if cl is not None and eta_anni is not None and eta_anni < 18:
        if d.get('cl_ped'):
            cl = d['cl_ped']
        else:
            cl = cl * (peso / 70.0) ** -0.25
            calcolo = (calcolo + "; " if calcolo else "") +                 "clearance pediatrica scalata da quella dell'adulto con l'allometria"
    if cl is not None and d.get('fe') and egfr and (egfr_atteso or 0) > 0:
        cl = cl * (1 - d['fe'] + d['fe'] * min(max(egfr / egfr_atteso, 0.0), 1.0))
    return (cl * peso if cl is not None else None,
            d['v'] * peso if d.get('v') is not None else None,
            d.get('fonte', ""), calcolo)


def concentrazione_attesa(cl, v, dose_die, tau, tinf, continua, momento='valle'):
    """
    Intervallo (bassa, alta) in cui può stare la concentrazione misurata, allo stato stazionario,
    con un compartimento e la clearance e il volume attesi, fatti variare dei fattori qui sopra.
    momento: 'valle' (fine intervallo), 'picco' (fine infusione) o 'css' (infusione continua).
    Restituisce None dove manca un dato.
    """
    import math as _m
    if cl is None or not dose_die or dose_die <= 0:
        return None
    if continua or momento == 'css':
        q = [dose_die / (c * 24.0) for c in (cl / FATTORE_CL, cl * FATTORE_CL)]
        return min(q), max(q)
    if v is None or not tau or tau <= 0:
        return None
    dose = dose_die * tau / 24.0
    ti = max(tinf or 0.0, 1e-6)
    fuori = []
    for c in (cl / FATTORE_CL, cl, cl * FATTORE_CL):
        for vv in (v / FATTORE_V, v, v * FATTORE_V):
            ke = c / vv
            if ke * ti > 100:
                continue
            cmax = (dose / (ti * c)) * (1 - _m.exp(-ke * ti)) / (1 - _m.exp(-ke * tau))
            fuori.append(cmax if momento == 'picco' else cmax * _m.exp(-ke * (tau - ti)))
    return (min(fuori), max(fuori)) if fuori else None

VERIFICA = """
Fonti e scelte dei modelli di popolazione
Ogni modello è confrontato voce per voce con l'articolo originale (parametri, unità, covariate,
variabilità, forma dell'errore residuo). Le librerie di modelli valgono solo come controllo
incrociato. Verifica aggiornata al 29/12/2026.

DAPTOMICINA
- Sotto i 4 mesi: Cohen-Wolkowiez 2012 (PMC3421038), 20 lattanti sotto i 120 giorni, EG 23–40
  settimane, dose singola 6 mg/kg, analisi non compartimentale: CL 21 mL/h/kg, V 0,21 L/kg,
  t1/2 6,2 h. Omega ricavati dall'intervallo pubblicato (CV 20% su CL, 30% su V).
- 4 mesi–17 anni: CL media e SD per fascia da Wei 2020, che non è un modello di popolazione e
  riprende Bradley 2014 (3–24 mesi) e Abdel-Rahman 2008 (2–17 anni). Volume = Vss delle due
  fonti primarie: 127,7 / 134,9 / 121,7 mL/kg a 3–6 / 7–12 / 13–24 mesi, 0,13 / 0,12 / 0,11 L/kg
  a 2–6 / 7–11 / 12–17 anni.
  Semplificazione: il volume centrale non è pubblicato, quindi il Vss sta in un solo
  compartimento. L'AUC non cambia; sotto i 12 anni l'emivita è più corta della pubblicata e la
  valle può essere sottostimata.
- 12–17 anni in emodialisi o dialisi peritoneale: Lim 2021, Tabella 3 (PMC7887886): CLren 22,6,
  CLnr 158, CL_HD 619 mL/h, Vss 5,9 L, BSV V1 11,2% e knr 8,78%, errore proporzionale 8,5% su
  scala lineare. Semplificazione: la clearance intradialitica non è modellata.
- Adulto: Soraluce 2018, Tabella 3 (θ renale 0,367). Lo 0,123 della riga "RE additive (log-scale)"
  è trattato come varianza, cioè SD 0,351 su scala log: gli autori non lo dichiarano, lo indica
  il rapporto fra residuo di ln(C) e IWRES nella Figura 1.
- Correzione renale sotto i 18 anni (scelta del servizio): retta di Dvorchik 2004 (popPK su 282
  soggetti), applicata come rapporto fra la CL all'eGFR del paziente e quella all'eGFR atteso per
  l'età, mai sopra 1. Nessun popPK pediatrico di daptomicina ha una covariata renale. I
  rapporti di AUC di Ye 2022 (Tabella 4) non sono usati perché vengono da simulazioni a q48h e
  sottostimano la riduzione. In dialisi sotto i 12 anni, dove Lim non si applica, vale la CL in
  dialisi di Dvorchik (0,269 L/h).
- eGFR atteso per l'età: Rhodin 2009, Tabella 2, serie empirica (112 mL/min, TM50 55,4
  settimane, Hill 3,33, esponente 0,632 sulla massa magra), indicizzata per 1,73 m². Vale circa
  30 mL/min/1,73 m² nel neonato a termine, 70 a 6 mesi, 90 a 1 anno. La serie teorica (121 /
  47,7 / 3,40), preferita dagli autori, richiede la massa grassa normale, di cui l'articolo non
  dà la frazione di grasso. Un riferimento fisso di 100 ridurrebbe la clearance dei lattanti con
  creatinina normale per la loro età.
  Senza altezza o sesso la correzione continua da eGFR non si applica e il referto lo dichiara.
  In dialisi o con una fascia di insufficienza renale dichiarata a mano la riduzione resta, sulla
  scala per 70 kg, che taglia un po' più del dovuto: ometterla triplicherebbe la clearance di un
  bambino in emodialisi.

CIPROFLOXACINA
- 0–18 anni (predefinito): Hirt 2021, Tabella 2 (costruzione più validazione): allometria
  riferita a 20 kg, covariate peso, eGFR ed età, omega CL 0,347, errore proporzionale 0,423 su
  scala lineare. L'eGFR è calcolato con la formula di Schwartz del 1976, come fanno gli autori,
  e non con quella del 2009 usata nel resto dell'app: con la seconda la clearance tipica
  sarebbe più bassa del 9%. Il 199 della Tabella 2 è l'eGFR mediano della coorte (24–1041), non
  un valore normale. Sotto 60 mL/min/1,73 m² (4 bambini nella coorte) è un'estrapolazione.
- 3 mesi–17 anni (alternativo): Rajagopalan 2003, Tabella II, che pubblica varianze: SD su scala
  log 0,300 (CL), 0,346 (Vc), 0,406 (Q), 0,310 (Vp); errore combinato 0,2666 e 0,0411 mg/L.
  Semplificazione: le correlazioni fra effetti casuali (Q-VC 0,80, Q-VP 0,79, VC-CL 0,69) non
  sono modellate. La dose endovenosa della Tabella V per AUC 13 mg·h/L è riprodotta entro lo
  0,12%. Sotto eGFR 100 la CL è ridotta sulla quota renale di Forrest: è un'assunzione, perché
  gli autori escludono l'uso del modello nell'insufficienza renale moderata o grave.
- Adulto: Forrest 1993, Tabella 2 ed equazione di CLT (PMC187899).
  Correzione dedotta (scelta del servizio): Vp 1,05 L/kg al posto dello 0,51 stampato. Con 0,51 i
  parametri medi a 70 kg danno t1/2β 3,7 h e Vβ 1,31 L/kg contro 6,5 h e 2,0 L/kg della stessa
  tabella; con 1,05 danno 5,9 h e 2,05 L/kg, in accordo con la Tabella 3 (V1 46 L, Vss 121 L,
  cioè Vp 1,07 L/kg).

DALBAVANCINA
- Pediatrico: modello Mariani DALMATA_F6_S3_priorV3 (26/11/2026), non pubblicato, 3 compartimenti,
  allometria a 70 kg; parametri della tabella 2 della bozza, forniti dall'autore. V3 è fisso a
  7,45 L, stimato con un priori da Carrothers 2020. La forma chiusa coincide con l'integrazione numerica delle equazioni differenziali
  (scarto massimo 1,5e-9) e le emivite (1,2 h; 5,1 e 34,9 giorni) con quelle della tabella 2.
- Adulto: Cojutti 2021, Tabella 3 (CL 0,106, V1 17,4, Q 0,103, V2 15,1; IIV 36/44/130/62%; b
  proporzionale 0,18). Semplificazione: Q è fisso, perché la sua IIV (130%, RSE 37%) non è
  identificabile con pochi prelievi.
- Adulto, trattamento prolungato: Baiardi 2025, Tabella 2 (CL 0,0273, V1 3,6, Q 0,0225, V2 6,4;
  IIV 22/17,3/55,9/30,1%; b proporzionale 0,144). Il peso di riferimento di 70 kg è assunto.
- Soglia: fAUC24/MIC 111,1 (Cojutti 2021) alla MIC 0,25 mg/L, breakpoint EUCAST v16.1 per
  Staphylococcus spp., con frazione libera 0,07: 16,53 mg/L.

CEFTRIAXONE
- 0,08–16,67 anni, terapia intensiva: Hartman 2021, Tabella 2 (PMC8505376), due compartimenti
  sulla concentrazione totale, che è quella che il laboratorio dosa. CL 0,708 L/h a 14 kg con
  esponente 0,67 sul peso e 0,575 sull'eGFR, V1 2,8 L con esponente 1,28, Q 1,77 L/h e V2 2,9 L
  non scalati sul peso, come nella tabella: la somma V1 + V2 a 14 kg riproduce lo 0,407 L/kg di
  volume di distribuzione totale che la discussione riporta.
- L'eGFR è calcolato con l'equazione di Schwartz 2012 sulla sola creatinina, 42,3 ×
  (altezza in metri/creatinina)^0,79, quella citata dagli autori, e non con la formula bedside
  del 2009 usata altrove nell'app: il modello è costruito su quella scala.
- IIV ed errore residuo della Tabella 2 sono varianze, non SD: la tabella pubblica una matrice a
  blocco CL–V1 con elemento 0,178, e con 0,135 e 0,427 letti come SD quella matrice non sarebbe
  definita positiva. Quindi omega 0,367 su CL e 0,653 su V1, errore proporzionale 0,244 su scala
  lineare. La lettura è confermata dalla PTA pubblicata, che si riproduce solo così.
  Semplificazione: la correlazione 0,74 fra CL e V1 non è modellata.
- La frazione libera non viene dal legame interno al modello di Hartman (Bmax 223 ×
  albumina/27, Kd 30,3 mg/L) ma dall'unica equazione di legame dell'app, quella di Tang 2026,
  validata su 176 coppie totale/libera pediatriche con errore medio +7,9%; quella di Hartman è
  stimata su 43 sole valli e gli autori la dichiarano imprecisa. Il legame non entra nella
  stima, tutta sulla totale: cambia solo la libera stampata. Con l'equazione dell'app la
  copertura risulta più bassa di quella dell'articolo: a MIC 0,5 mg/L 92,7% contro 96,8% e a
  MIC 2,0 mg/L 41,1% contro 60,8% con 100 mg/kg/die.
- Sopra 120 mL/min/1,73 m² di eGFR e sopra 25 kg la coorte ha pochi pazienti e gli autori
  escludono di trarne indicazioni di dose. La terapia sostitutiva renale era criterio di
  esclusione: con CRRT la clearance extracorporea aggiunta è un'estrapolazione.

AMINOGLICOSIDI
- Gentamicina: Llanos-Paez 2017, Tabella 2 (PMC5527572): massa magra di Al-Sallami con esponente
  0,75, maturazione fissata dagli autori su Rhodin, BSV 16% e BOV 20,7% su CL, 21,5% su V1,
  62,4% su V2, errore 27,5% + 0,04 mg/L. Come fanno gli autori, una creatinina misurata sotto
  30 µmol/L (0,34 mg/dL) è sostituita con quella attesa per età e sesso.
- Amikacina: Alhadab 2018 (PMC5913936), senza covariata renale.
- Tobramicina in fibrosi cistica: Hennig 2008 (PMC2291370), errore esponenziale 19%; Q e Vper non
  sono scalati sul peso, come nell'articolo.
- Llanos-Paez applicato ad amikacina e tobramicina è un'analogia di classe.

VALORI ASSUNTI, PERCHÉ LA FONTE NON LI DÀ
- Daptomicina sotto i 18 anni, fuori dal modello di Lim: errore residuo 0,12; omega del volume 0,25 dai 4 mesi in su (le
  dispersioni pubblicate, CV 9–25%, vengono da gruppi di 5–8 bambini con dose singola).
- Lim 2021: scalatura lineare sul peso con riferimento 40 kg, il peso secco medio delle
  simulazioni. L'articolo non testa covariate e in un paziente obeso non trova correlazione fra
  volume e peso: il Cmax può essere sottostimato.
- Hirt 2021: costante di Schwartz 0,55 a tutte le età, perché l'articolo non riporta quella usata.
- Forrest 1993: errore residuo 15% su scala lineare. L'articolo dice che la SD cresce linearmente
  con il valore vero e non ne pubblica i coefficienti.
- Alhadab 2018: errore residuo 25% + 0,5 mg/L. L'articolo stampa 2,28% CV, probabile refuso di
  22,8%.

LIVELLI FUORI DA QUANTO LA DOSE PUÒ DARE (REFERTO DI CONSULENZA)
- Per ogni farmaco del referto la clearance e il volume tipici vengono dalla scheda tecnica
  (models.PK_ATTESA, documento docs/fonti/pk-attesa-referto.md). Con quelli l'app calcola a un
  compartimento la concentrazione che quella dose dà, e la fa variare: la clearance di 4 volte, il
  volume di 3. Una concentrazione fuori da quell'intervallo fa scattare l'avviso.
- Il fattore 4 è una scelta del servizio, la stessa soglia a 3 deviazioni standard della TDM
  bayesiana. Sono valori tipici di popolazione, senza variabilità individuale: riconoscono un errore
  di un ordine di grandezza, non stimano la dose.
- Il controllo non si fa con una depurazione extrarenale in corso, e con un'emivita attesa oltre le
  12 ore resta il solo limite superiore, perché prima dello stato stazionario una concentrazione
  bassa è normale. Voriconazolo (cinetica non lineare) e colistimetato (profarmaco) restano senza
  valore atteso, dichiarato nel referto.
- La quota renale dichiarata dalla scheda segue il filtrato stimato, così un paziente anurico non
  risulta impossibile. Sotto i 18 anni vale la clearance pediatrica pubblicata, o l'allometria.

LIVELLI INCOERENTI FRA LORO (REFERTO DI CONSULENZA)
- Dove il referto usa una coppia picco-valle, controlla che i due numeri possano venire dallo stesso
  intervallo di somministrazione: valle non più bassa del picco prelevato prima, prelievi invertiti o
  allo stesso istante, picco preso durante l'infusione, due livelli che differiscono di meno
  dell'errore analitico assunto del 10% (scelta del servizio, non una misura dei metodi in uso).
- Sono conseguenze dell'aritmetica del modello a un compartimento con cui si ricavano AUC ed emivita,
  non giudizi sul farmaco. Il referto di consulenza non ha un modello di popolazione, quindi non può
  dire se una singola concentrazione sia improbabile: quello lo fa solo la TDM bayesiana.
- Anche questo avviso chiede la spunta: i passi precedenti restano compilabili, valutazione e referto
  si vedono dopo. Chi procede trova l'avviso scritto nel referto.

DUE AVVISI, NESSUN BLOCCO DELLA PROPOSTA
Nessuno dei due avvisi cambia la dose calcolata (scelta di Marcello del 30/12/2026). Ciascuno chiede
una spunta: finché non è spuntato, proposta e referto non si vedono, così l'avviso non può essere
ignorato. La spunta si azzera quando cambiano i dati che hanno fatto scattare l'avviso.

LIVELLI FUORI DALLA POPOLAZIONE
- L'avviso scatta quando un parametro individuale dista più di 3 deviazioni standard (omega) dal
  valore di popolazione, o quando la stima manca un livello di oltre 3 volte l'errore residuo. Nomina
  il valore e invita a controllare orari, dosi, sede del prelievo e valore del laboratorio.
- La soglia è una scelta del servizio: su 3285 pazienti simulati dai modelli dell'app, con livelli
  corretti, scatta in 1 caso.
- Limite: una valle isolata troppo bassa può essere compatibile con una clearance alta e non far
  scattare l'avviso.

FUORI SCHEDA TECNICA (TETTO DI DOSE)
- L'avviso scatta quando la dose proposta supera la dose più alta delle schede PIGATO per quel farmaco
  e quell'età. Il referto scrive il tetto, la sua fonte e la dose proposta. Nella fibrosi cistica
  valgono i tetti più alti di tobramicina, amikacina e piperacillina.
- Il tetto copre tutti e 35 i farmaci del referto. Nelle associazioni è riferito al componente dosato
  (piperacillina, ampicillina, ceftazidima, meropenem, ceftolozano, aztreonam, trimetoprim), come nelle
  schede. Per l'aztreonam-avibactam le schede non danno una dose pediatrica, quindi sotto i 18 anni non
  c'è tetto.
- Per gli azoli l'avviso aggiunge l'aumento guidato dal TDM, che esce dalla scheda tecnica per
  disegno: voriconazolo e posaconazolo fino al doppio della dose giornaliera accorciando l'intervallo,
  fluconazolo e isavuconazolo +25–50% (Gatti 2022, Crit Care 26:178, tab. 1, che non pubblica dosi
  massime).
- Gli aminoglicosidi si somministrano ogni 24 ore: gli intervalli più lunghi servono solo quando la
  valle non scende in tempo.

CONTROLLO DEL CALCOLO
- 100 casi confrontati con mapbayr 0.10.2 e mrgsolve 2.0.1 in R, e valori a priori ricalcolati in R
  dalle equazioni degli articoli. Script ed esiti nella cartella verifica/ del repository.
"""

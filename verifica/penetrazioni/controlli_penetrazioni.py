"""
Ricalcolo dei Kp di cefazolina, ceftriaxone e oxacillina dalle cifre pubblicate.

Ogni controllo parte dai numeri grezzi dell'articolo (concentrazioni, non rapporti) e
ricava il valore messo in pigato_bayes/data/penetration.json, così che il passaggio da
rapporto totale/totale a rapporto libero/libero sia verificabile.

    python3 verifica/penetrazioni/controlli_penetrazioni.py
"""
import json
import math
import sys
from pathlib import Path

RADICE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(RADICE))

DATI = json.loads((RADICE / 'pigato_bayes' / 'data' / 'penetration.json').read_text(encoding='utf-8'))


def kp(molecola, sede, chiave='kp'):
    return DATI['molecules'][molecola]['sites'][sede][chiave]


# Legame saturabile a un sito, con i siti scalati sull'albumina. Gli stessi parametri che
# l'app usa per ricavare la concentrazione libera dalla totale, scritti qui per intero così
# che questo controllo non dipenda dal codice dell'app.
#   cefazolina  Bmax 210 x (alb/39)^0,571 mg/L, Kd 53,7 mg/L  (De Cock 2017)
#   ceftriaxone Bmax 285,8 x (alb/45) mg/L,     Kd 15,5 mg/L  (Tang 2026)
LEGAME = {
    'cefazolina': {'bmax': 210.0, 'alb_rif': 39.0, 'exp': 0.571, 'kd': 53.7},
    'ceftriaxone': {'bmax': 285.8, 'alb_rif': 45.0, 'exp': 1.0, 'kd': 15.5},
}


def libera(ct, albumina_g_l, chiave):
    """Frazione libera dalla concentrazione totale, con il legame saturabile."""
    m = LEGAME[chiave]
    bmax = m['bmax'] * (albumina_g_l / m['alb_rif']) ** m['exp']
    a = ct - bmax - m['kd']
    cu = 0.5 * (a + math.sqrt(a * a + 4 * m['kd'] * ct))
    return cu / ct


def riga(nome, atteso, calcolato, dentro):
    ok = dentro(calcolato)
    print(f"{'ok ' if ok else 'NO '} {nome}: atteso {atteso}, calcolato {calcolato:.4f}")
    return ok


def main():
    esiti = []

    print("== Cefazolina, liquor (Le Turnier 2020, Moore 1981)")
    # Css plasmatica misurata 58,1 mg/L, albumina di riferimento del modello De Cock (39 g/L)
    fu58 = libera(58.1, 39.0, 'cefazolina')
    print(f"   frazione libera a Css 58,1 mg/L e albumina 39 g/L: {fu58:.3f}")
    esiti.append(riga("liquor con meningite 0,043 / fu", "0,18 (typ)",
                      0.043 / fu58, lambda v: abs(v - kp('Cefazolin', 'cns')['typ']) < 0.01))
    esiti.append(riga("liquor senza meningite 0,021 / fu", "0,09 (min)",
                      0.021 / fu58, lambda v: abs(v - kp('Cefazolin', 'cns')['min']) < 0.01))
    esiti.append(riga("liquor IQR alto 0,084 / fu", "0,35 (max)",
                      0.084 / fu58, lambda v: abs(v - kp('Cefazolin', 'cns')['max']) < 0.02))
    # controllo incrociato: Moore 1981, liquor 11,3% del siero in terapia multidose ad alte dosi
    fu360 = libera(360.0, 39.0, 'cefazolina')
    print(f"   controllo incrociato Moore: a siero 360 mg/L la frazione libera è {fu360:.3f}, "
          f"quindi 0,113 / fu = {0.113 / fu360:.2f} (stesso ordine del typ)")

    print("== Cefazolina, osso (Yamada 2011 e Leigh 1985 via Thabit 2019)")
    esiti.append(riga("spongioso anca 42,6 / 170,3", "0,25 (typ)",
                      42.6 / 170.3, lambda v: abs(v - kp('Cefazolin', 'bone')['typ']) < 0.01))
    esiti.append(riga("spongioso ginocchio 30,4 / 170,3", "0,18 (min)",
                      30.4 / 170.3, lambda v: abs(v - kp('Cefazolin', 'bone')['min']) < 0.01))
    esiti.append(riga("femore 32,1 / 64,8", "0,50 (max)",
                      32.1 / 64.8, lambda v: abs(v - kp('Cefazolin', 'bone')['max']) < 0.01))

    print("== Cefazolina, cute (Brill 2014: rapporto già libero/libero, nessuna conversione)")
    k = kp('Cefazolin', 'skin')
    esiti.append(riga("non obesi 1,02 nella voce", "min 0,70 typ 1,00 max 1,41",
                      k['typ'], lambda v: k['min'] == 0.70 and v == 1.00 and k['max'] == 1.41))

    print("== Ceftriaxone, liquor (Boast 2024: misura sul libero, nessuna conversione)")
    k = kp('Ceftriaxone', 'cns')
    esiti.append(riga("penetrazione 0,201 e IC 0,059-0,686", "min 0,06 typ 0,20 max 0,69",
                      k['typ'], lambda v: k['min'] == 0.06 and v == 0.20 and k['max'] == 0.69))
    esiti.append(riga("stesso valore nella voce pediatrica", "0,20",
                      kp('Ceftriaxone', 'cns', 'ped_kp')['typ'], lambda v: v == k['typ']))
    # Grégoire 2019: il rapporto adulto è su plasma totale e viene da prelievi tardivi
    fu_cef = libera(63.55, 45.0, 'ceftriaxone')
    print(f"   Grégoire: a plasma totale 63,55 mg/L il modello dà frazione libera {fu_cef:.3f} "
          f"(misurata 0,076); 0,1439 / 0,0757 = {0.1439 / 0.0757:.2f}, cioè sopra 1: sono prelievi "
          f"lombari a 12 h mediane, non un rapporto all'equilibrio, e non sono usati come Kp")

    print("== Ceftriaxone, osso (Garazzino 2011 e Gergs 2014)")
    esiti.append(riga("spongioso 30,8 / 128,4", "0,24 (typ; l'articolo scrive 24,3%)",
                      30.8 / 128.4, lambda v: abs(v - kp('Ceftriaxone', 'bone')['typ']) < 0.01))
    esiti.append(riga("corticale 9,6 / 128,4", "0,08 (min; l'articolo scrive 7,8%)",
                      9.6 / 128.4, lambda v: abs(v - kp('Ceftriaxone', 'bone')['min']) < 0.01))

    print("== Ceftriaxone, addome (Steib 1993)")
    esiti.append(riga("inizio 8,7 / 89", "fra min 0,09 e max 0,11",
                      8.7 / 89, lambda v: kp('Ceftriaxone', 'abdomen')['min'] - 0.005 <= v
                      <= kp('Ceftriaxone', 'abdomen')['max']))
    esiti.append(riga("fine 4,5 / 41", "fra min 0,09 e max 0,11",
                      4.5 / 41, lambda v: kp('Ceftriaxone', 'abdomen')['min'] <= v
                      <= kp('Ceftriaxone', 'abdomen')['max'] + 0.005))

    print("== Oxacillina, osso (Fitzgerald 1978 via Thabit 2019)")
    esiti.append(riga("corticale 4,0 / 18,9", "0,21 (typ)",
                      4.0 / 18.9, lambda v: abs(v - kp('Oxacillin', 'bone')['typ']) < 0.01))
    esiti.append(riga("sinovia 3,4 / 18,9", "0,18 (min)",
                      3.4 / 18.9, lambda v: abs(v - kp('Oxacillin', 'bone')['min']) < 0.01))

    print("== Oxacillina, liquor (Schievink 1993 e Le Turnier 2020, cloxacillina)")
    k = kp('Oxacillin', 'cns')
    esiti.append(riga("meningi non infiammate 0,03 sul libero", "0,03 (typ e min)",
                      k['typ'], lambda v: v == 0.03 and k['min'] == 0.03))
    esiti.append(riga("meningite 0,028 / frazione libera assunta 0,10", "0,28 (max)",
                      0.028 / 0.10, lambda v: abs(v - k['max']) < 0.01))

    print("== Coerenza interna delle tre voci")
    for nome in ('Cefazolin', 'Ceftriaxone', 'Oxacillin'):
        mol = DATI['molecules'][nome]
        assert set(mol['sites']) == set(DATI['site_labels']), f"{nome}: sedi incomplete"
        for sede, s in mol['sites'].items():
            assert s['q'] in DATI['quality_it'], f"{nome}/{sede}: qualità {s['q']} sconosciuta"
            for chiave in ('kp', 'ped_kp'):
                k = s.get(chiave)
                if k:
                    assert k['min'] <= k['typ'] <= k['max'], f"{nome}/{sede}/{chiave}: typ fuori da min-max"
                    assert k['basis'] in ('free', 'urinary'), \
                        f"{nome}/{sede}/{chiave}: base {k['basis']}, attesa free o urinary"
            if s['q'] == 'ND':
                assert s['kp'] is None and s['ped_kp'] is None, f"{nome}/{sede}: ND con un Kp"
            if s['q'] != 'ND':
                assert s['refs'], f"{nome}/{sede}: nessun riferimento"
    print("ok  sedi, qualità, min <= typ <= max, base e riferimenti")

    print("== Base dei Kp nelle altre molecole (verifica del 30/12/2026)")
    # Katsube 2019: AUC ELF/plasma totale 0,101 e ELF/plasma libero 0,239, quindi fu = 0,42
    fu_cef = DATI['molecules']['Cefiderocol']['fu']
    esiti.append(riga("cefiderocolo, frazione libera dai due rapporti di Katsube 2019", "0,42 (fu)",
                      0.101 / 0.239, lambda v: abs(v - fu_cef) < 0.01))
    # Kawaguchi 2022: penetrazione nel paziente 1,4 volte quella del sano, su base libera
    k = DATI['molecules']['Cefiderocol']['sites']['lung']['kp']
    esiti.append(riga("cefiderocolo polmone, 0,239 x 1,4 nel paziente", "0,34 (typ)",
                      0.239 * 1.4, lambda v: abs(v - k['typ']) < 0.01))
    assert k['basis'] == 'free', "cefiderocolo polmone: i rapporti sono su plasma non legato"
    # Kontou 2011: secrezioni bronchiali/plasma 1,16 +/- 0,59 sulle concentrazioni totali
    k = DATI['molecules']['Ciprofloxacin']['sites']['lung']['kp']
    esiti.append(riga("ciprofloxacina polmone, 1,16 - 0,59", "0,57 (min)",
                      1.16 - 0.59, lambda v: abs(v - k['min']) < 0.01))
    esiti.append(riga("ciprofloxacina polmone, 1,16 + 0,59", "1,75 (max)",
                      1.16 + 0.59, lambda v: abs(v - k['max']) < 0.01))
    assert DATI['molecules']['Vancomycin']['sites']['skin']['kp'] is None, \
        "vancomicina cute: nessuna fonte pubblica un rapporto cutaneo"
    print("ok  cefiderocolo, ciprofloxacina e vancomicina")

    print("== Matrice del sito")
    fluido = [(n, sede, chiave)
              for n, mol in DATI['molecules'].items()
              for sede, s in mol['sites'].items()
              for chiave in ('kp', 'ped_kp')
              if (s.get(chiave) or {}).get('matrice') == 'fluido']
    for n, sede, chiave in fluido:
        k = DATI['molecules'][n]['sites'][sede][chiave]
        assert sede in ('cns', 'lung'), f"{n}/{sede}: matrice fluido fuori da liquor ed ELF"
        assert k['basis'] == 'total', f"{n}/{sede}/{chiave}: matrice fluido su base {k['basis']}"
    print(f"ok  {len(fluido)} voci in liquor o ELF dichiarano la matrice priva di proteine")

    print()
    if all(esiti):
        print(f"Tutti i {len(esiti)} ricalcoli coincidono con la voce del dataset.")
        return 0
    print(f"{esiti.count(False)} ricalcoli su {len(esiti)} non coincidono.")
    return 1


if __name__ == '__main__':
    raise SystemExit(main())

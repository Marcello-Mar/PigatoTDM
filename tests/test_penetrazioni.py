"""Controlli sul dataset delle penetrazioni tissutali (pigato_bayes/data/penetration.json)."""
import json
import math
from pathlib import Path

import pytest

DATI = json.loads((Path(__file__).resolve().parents[1] / 'pigato_bayes' / 'data' / 'penetration.json')
                  .read_text(encoding='utf-8'))
MOLECOLE = DATI['molecules']
TRE = ('Cefazolin', 'Ceftriaxone', 'Oxacillin')

# Legame saturabile della cefazolina (De Cock 2017): Bmax 210 x (alb/39)^0,571 mg/L, Kd 53,7 mg/L
CEFAZOLINA_LEGAME = {'bmax': 210.0, 'alb_rif': 39.0, 'exp': 0.571, 'kd': 53.7}


def frazione_libera(ct, albumina_g_l, m):
    bmax = m['bmax'] * (albumina_g_l / m['alb_rif']) ** m['exp']
    a = ct - bmax - m['kd']
    return 0.5 * (a + math.sqrt(a * a + 4 * m['kd'] * ct)) / ct


def kp(molecola, sede, chiave='kp'):
    return MOLECOLE[molecola]['sites'][sede][chiave]


# ------------------------------------------------------------------ struttura
@pytest.mark.parametrize('nome', TRE)
def test_le_tre_molecole_sono_nel_dataset(nome):
    assert nome in MOLECOLE
    assert set(MOLECOLE[nome]['sites']) == set(DATI['site_labels'])


@pytest.mark.parametrize('nome', sorted(MOLECOLE))
def test_coerenza_di_ogni_voce(nome):
    for sede, s in MOLECOLE[nome]['sites'].items():
        assert s['q'] in DATI['quality_it'], f"{nome}/{sede}: qualità sconosciuta"
        for chiave in ('kp', 'ped_kp'):
            k = s.get(chiave)
            if k:
                assert k['min'] <= k['typ'] <= k['max'], f"{nome}/{sede}/{chiave}"
        if s['q'] == 'ND':
            assert s['kp'] is None and s['ped_kp'] is None, f"{nome}/{sede}: ND con un Kp"


@pytest.mark.parametrize('nome', TRE)
def test_base_dichiarata_libero_libero(nome):
    # Il referto calcola il rapporto al sito come (totale x Kp x frazione libera), cioè
    # (libera nel plasma x Kp): per queste tre molecole, la cui regola porta una frazione
    # libera, il Kp deve essere un rapporto libero/libero.
    for sede, s in MOLECOLE[nome]['sites'].items():
        for chiave in ('kp', 'ped_kp'):
            k = s.get(chiave)
            if k:
                attesa = 'urinary' if sede == 'urine' else 'free'
                assert k['basis'] == attesa, f"{nome}/{sede}/{chiave}: base {k['basis']}"


@pytest.mark.parametrize('nome', TRE)
def test_ogni_voce_con_un_kp_ha_una_fonte(nome):
    for sede, s in MOLECOLE[nome]['sites'].items():
        if s['q'] != 'ND':
            assert s['refs'], f"{nome}/{sede}: nessun riferimento"
        if s.get('ped_kp'):
            assert s['ped_refs'], f"{nome}/{sede}: Kp pediatrico senza riferimento"


# ------------------------------------------------- ricalcolo dalle cifre pubblicate
def test_cefazolina_liquor_dal_rapporto_sul_totale():
    # Le Turnier 2020: liquor/plasma 4,3% (IQR 2,9-8,4) con Css plasmatica 58,1 mg/L;
    # 2,1% senza meningite. Convertiti con la frazione libera del legame saturabile.
    fu = frazione_libera(58.1, 39.0, CEFAZOLINA_LEGAME)
    assert fu == pytest.approx(0.244, abs=0.005)
    k = kp('Cefazolin', 'cns')
    assert 0.043 / fu == pytest.approx(k['typ'], abs=0.01)
    assert 0.021 / fu == pytest.approx(k['min'], abs=0.01)
    assert 0.084 / fu == pytest.approx(k['max'], abs=0.02)


def test_cefazolina_osso_dalle_concentrazioni():
    k = kp('Cefazolin', 'bone')
    assert 42.6 / 170.3 == pytest.approx(k['typ'], abs=0.01)   # spongioso anca, Yamada 2011
    assert 30.4 / 170.3 == pytest.approx(k['min'], abs=0.01)   # spongioso ginocchio
    assert 32.1 / 64.8 == pytest.approx(k['max'], abs=0.01)    # femore, Leigh 1985


def test_cefazolina_cute_e_gia_libero_su_libero():
    # Brill 2014 misura fAUC(tessuto)/fAUC(plasma): 1,02 (0,85-1,41) nei non obesi,
    # 0,70 (0,68-0,83) negli obesi gravi. Nessuna conversione.
    k = kp('Cefazolin', 'skin')
    assert (k['min'], k['typ'], k['max']) == (0.70, 1.00, 1.41)
    assert 'fAUC' in k['conv']


def test_ceftriaxone_liquor_viene_dalla_misura_sul_libero():
    # Boast 2024: ceftriaxone libero dosato sia nel siero sia nel liquor in 98 bambini,
    # penetrazione 0,201 (IC 95% 0,059-0,686).
    k = kp('Ceftriaxone', 'cns')
    assert (k['min'], k['typ'], k['max']) == (0.06, 0.20, 0.69)
    assert kp('Ceftriaxone', 'cns', 'ped_kp')['typ'] == k['typ']
    assert MOLECOLE['Ceftriaxone']['sites']['cns']['q'] == 'measured'


def test_ceftriaxone_osso_dalle_concentrazioni():
    # Garazzino 2011: plasma 128,4; spongioso 30,8; corticale 9,6.
    k = kp('Ceftriaxone', 'bone')
    assert 30.8 / 128.4 == pytest.approx(k['typ'], abs=0.01)
    assert 9.6 / 128.4 == pytest.approx(k['min'], abs=0.01)


def test_ceftriaxone_addome_dalle_concentrazioni():
    # Steib 1993: plasma da 89 a 41 mg/L, grasso epiploico da 8,7 a 4,5 mg/g.
    k = kp('Ceftriaxone', 'abdomen')
    assert k['min'] - 0.005 <= 8.7 / 89 <= k['max']
    assert k['min'] <= 4.5 / 41 <= k['max'] + 0.005


def test_ceftriaxone_polmone_non_e_misurato():
    # Nessun rapporto ELF/plasma del ceftriaxone è pubblicato nell'uomo.
    s = MOLECOLE['Ceftriaxone']['sites']['lung']
    assert s['kp'] is None and s['q'] == 'extrapolated'


def test_oxacillina_osso_dalle_concentrazioni():
    # Fitzgerald 1978: siero 18,9; corticale 4,0; sinovia 3,4.
    k = kp('Oxacillin', 'bone')
    assert 4.0 / 18.9 == pytest.approx(k['typ'], abs=0.01)
    assert 3.4 / 18.9 == pytest.approx(k['min'], abs=0.01)


def test_oxacillina_liquor_e_analogia_dichiarata():
    # Schievink 1993 sulla cloxacillina: liquor allo stato stazionario 3% della
    # concentrazione libera plasmatica, meningi non infiammate.
    s = MOLECOLE['Oxacillin']['sites']['cns']
    assert s['q'] == 'extrapolated'
    assert s['kp']['typ'] == 0.03
    assert 0.028 / 0.10 == pytest.approx(s['kp']['max'], abs=0.01)
    assert 'CLOXACILLIN' in s['kp']['cond'].upper()


def test_valori_assunti_sono_dichiarati():
    # L'unico Kp che poggia su un valore assunto è l'occhio del ceftriaxone: la fonte
    # non dà la concentrazione sierica appaiata.
    occhio = MOLECOLE['Ceftriaxone']['sites']['eye']
    assert occhio['q'] == 'weak-human'
    assert 'ASSUMED' in occhio['kp']['cond']
    assert 'assunto' in occhio['text_it']


@pytest.mark.parametrize('nome', TRE)
def test_voci_senza_kp_non_nascondono_il_testo_ai_bambini(nome):
    # Sotto i 18 anni il referto preferisce ped_text_it: in una voce senza Kp un
    # "Nessun dato." lì cancellerebbe la spiegazione proprio per i pazienti dell'app.
    # O ripete il contenuto, o resta vuoto e il referto ricade su text_it.
    for sede, s in MOLECOLE[nome]['sites'].items():
        if s['kp'] is None and s['ped_kp'] is None and sede != 'urine':
            ped = s['ped_text_it']
            assert ped == '' or len(ped) > 60, f"{nome}/{sede}: ped_text_it povero ({ped!r})"


def test_ceftriaxone_polmone_lo_dice_anche_ai_bambini():
    ped = MOLECOLE['Ceftriaxone']['sites']['lung']['ped_text_it']
    assert 'ELF' in ped and 'nessuna età' in ped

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


# ---------------------------------------------------------------------------
# Base libera o totale nelle molecole diverse dalle tre con legame saturabile
# ---------------------------------------------------------------------------

def test_cefiderocolo_polmone_sulla_base_libera_della_fonte():
    """I rapporti pubblicati del cefiderocolo nell'ELF sono su plasma non legato."""
    k = kp('Cefiderocol', 'lung')
    assert k['basis'] == 'free'
    # Katsube 2021 nei ventilati: 0,21 a fine infusione e 0,55 a 2 h; Kawaguchi 2022: 34%
    assert (k['min'], k['typ'], k['max']) == (0.21, 0.34, 0.55)
    assert 'non legato' in k['conv'].lower() or 'NON LEGATO' in k['conv']


def test_frazione_libera_del_cefiderocolo_dal_rapporto_delle_due_basi():
    """Katsube 2019: ELF/plasma totale 0,101 e ELF/plasma libero 0,239, quindi fu 0,42."""
    assert MOLECOLE['Cefiderocol']['fu'] == pytest.approx(0.101 / 0.239, abs=0.01)


def test_ciprofloxacina_polmone_usa_il_solo_dato_umano():
    """L'ELF/plasma libero ~4,0 viene dal ratto: resta il dato umano di Kontou 2011."""
    k = kp('Ciprofloxacin', 'lung')
    assert (k['min'], k['typ'], k['max']) == (0.57, 1.16, 1.75)
    assert k['basis'] == 'total' and MOLECOLE['Ciprofloxacin']['sites']['lung']['q'] == 'weak-human'
    assert 'RATTO' in k['cond']


def test_voriconazolo_cute_libero_su_libero():
    """Kirbs 2019 misura il non legato sia nell'interstizio sia nel plasma."""
    k = kp('Voriconazole', 'skin')
    assert k['basis'] == 'free' and k['typ'] == 1.0 and k['min'] == 0.35


def test_vancomicina_cute_senza_kp_e_lo_dichiara():
    """Nessuno dei due studi pubblica un rapporto cute/plasma: il 66% è l'ascite."""
    s = MOLECOLE['Vancomycin']['sites']['skin']
    assert s['kp'] is None and s['q'] == 'ND'
    for testo in (s['text_it'], s['ped_text_it']):
        assert 'ascite' in testo or 'addominale' in testo
    # il dato addominale resta dov'è misurato
    assert kp('Vancomycin', 'abdomen')['max'] == 0.66


@pytest.mark.parametrize('molecola,sede', [
    ('Ampicillin', 'cns'), ('Piperacillin + tazobactam', 'cns'), ('Meropenem', 'cns'),
    ('Ceftazidime', 'lung'), ('Cefepime', 'lung'), ('Ceftobiprole', 'lung'),
    ('Aztreonam + avibactam', 'cns')])
def test_liquor_ed_elf_dichiarano_la_matrice_priva_di_proteine(molecola, sede):
    """Dove il Kp è totale/totale ma misurato in liquor o ELF la matrice è dichiarata."""
    k = kp(molecola, sede)
    assert k['basis'] == 'total' and k['matrice'] == 'fluido'


def test_la_matrice_fluido_non_sta_sugli_omogenati():
    """Osso, cute e addome restano senza la dichiarazione: l'omogenato contiene il legato."""
    for molecola, mol in MOLECOLE.items():
        for sede in ('bone', 'skin', 'abdomen'):
            s = mol['sites'].get(sede) or {}
            for chiave in ('kp', 'ped_kp'):
                k = s.get(chiave)
                assert not (k or {}).get('matrice'), f"{molecola}/{sede}/{chiave}"


def test_nessuna_voce_free_porta_anche_la_matrice():
    """Un Kp libero/libero non ha bisogno della dichiarazione sulla matrice."""
    for molecola, mol in MOLECOLE.items():
        for sede, s in mol['sites'].items():
            for chiave in ('kp', 'ped_kp'):
                k = s.get(chiave) or {}
                if k.get('basis') == 'free':
                    assert 'matrice' not in k, f"{molecola}/{sede}/{chiave}"

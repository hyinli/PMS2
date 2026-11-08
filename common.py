import os
BASE_DIR = 'e:\\2026all\\2026paper\\mypaper\\PMS2'
W_DIR = os.path.join(BASE_DIR, 'W')
RESULTS = os.path.join(W_DIR, 'results')
TABLES = os.path.join(W_DIR, 'tables')
RAW_CSV = os.path.join(BASE_DIR, 'final_divine_474.csv')
for _d in (W_DIR, RESULTS, TABLES):
    os.makedirs(_d, exist_ok=True)
EPITOPE = 'CHSNQEDTG'
BINDER = 'CDTQNRKSG'
GLOBAL_SEED = 42
KD_HYDROPATHY = {'I': 4.5, 'V': 4.2, 'L': 3.8, 'F': 2.8, 'C': 2.5, 'M': 1.9, 'A': 1.8, 'G': -0.4, 'T': -0.7, 'S': -0.8, 'W': -0.9, 'Y': -1.3, 'P': -1.6, 'H': -3.2, 'E': -3.5, 'Q': -3.5, 'D': -3.5, 'N': -3.5, 'K': -3.9, 'R': -4.5}
AA_CHARGE = {'K': 1.0, 'R': 1.0, 'H': 0.25, 'D': -1.0, 'E': -1.0}
HB_DONOR = set('K R H S T N Q C Y W'.split())
HB_ACCEPTOR = set('S T N Q D E C Y H W'.split())
COULOMB_CONST = 332.0
CONTACT_R = 4.5
DIELECTRIC = 30.0
HB_FAVORABLE = -1.2
HB_UNSATISFIED = 0.4
HYDRO_SCALE = 0.35
MISMATCH_PENALTY = 1.0
AA_LIST = 'ACDEFGHIKLMNPQRSTVWY'

def pair_energy(a: str, b: str) -> float:
    ha, hb = (KD_HYDROPATHY[a], KD_HYDROPATHY[b])
    qa, qb = (AA_CHARGE.get(a, 0.0), AA_CHARGE.get(b, 0.0))
    e_elec = COULOMB_CONST / (DIELECTRIC * CONTACT_R) * qa * qb
    a_don, a_acc = (a in HB_DONOR, a in HB_ACCEPTOR)
    b_don, b_acc = (b in HB_DONOR, b in HB_ACCEPTOR)
    if a_don and b_acc or (a_acc and b_don):
        e_hb = HB_FAVORABLE
    elif a_don and b_don or (a_acc and b_acc):
        e_hb = HB_UNSATISFIED
    else:
        e_hb = 0.0
    e_hydro = -HYDRO_SCALE * (ha / 4.5) * (hb / 4.5) if ha > 0 and hb > 0 else 0.0
    e_mm = MISMATCH_PENALTY if ha < -2.0 and hb > 2.0 or (ha > 2.0 and hb < -2.0) else 0.0
    return float(e_elec + e_hb + e_hydro + e_mm)

def interface_energy(binder: str, epitope: str, w_decay: float=0.5) -> float:
    n = len(binder)
    total = 0.0
    for i in range(n):
        for j in range(n):
            w = 2 ** (-abs(i - j) / 2.0)
            total += w * pair_energy(binder[i], epitope[j])
    return float(total)

def net_charge(seq: str) -> float:
    return sum((AA_CHARGE.get(c, 0.0) for c in seq))

def mean_hydropathy(seq: str) -> float:
    return float(sum((KD_HYDROPATHY[c] for c in seq)) / len(seq))

def read_signal_pool():
    import pandas as pd
    df = pd.read_csv(RAW_CSV)
    return df

def pool_gene_symbols(df):
    return df['Protein_ID'].str.split('|').str[2].str.split('_').str[0]

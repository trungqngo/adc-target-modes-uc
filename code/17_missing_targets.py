"""Bước 17 — hai đích ADC bị bỏ sót: HER2 (ERBB2) và B7-H3 (CD276).

HER2: disitamab vedotin và trastuzumab deruxtecan đều dùng được ở ung thư biểu mô
niệu, nên HER2 thuộc thế hệ đích SỚM cùng NECTIN-4 và TROP-2.
B7-H3: ifinatamab deruxtecan đang phát triển cho ung thư tế bào nhỏ, nên nó là ứng
viên cho thế hệ đích MUỘN cùng DLL3 và SEZ6.

Chạy đúng mô hình của bài, trên cả hai trục (thang 50 gen và tâm đồng thuận đã bỏ
gen đích), cộng giá trị ở điểm cuối NE.
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, REF, CAF, z, rank_score, gene_z, first_present,
                 progression_score, proliferation, basal_luminal, quintiles, banner)

NEW = {'HER2 (ERBB2)': ['ERBB2'], 'B7-H3 (CD276)': ['CD276'],
       'NECTIN-4': ['NECTIN4', 'PVRL4'], 'TROP-2': ['TACSTD2']}
DROP = ['NECTIN4', 'PVRL4', 'TACSTD2', 'SEZ6', 'DLL3', 'ERBB2', 'CD276']


def ne_centroid_cor(logx):
    cent = pd.read_csv(f'{REF}/centroids_consensusMIBC.csv')
    cent['hgnc_symbol'] = cent['hgnc_symbol'].astype(str)
    inside = sorted(set(cent.hgnc_symbol) & set(DROP))
    cent = cent[~cent.hgnc_symbol.isin(DROP)]
    keep = [g for g in cent.hgnc_symbol if g in logx.index]
    c = cent.drop_duplicates('hgnc_symbol').set_index('hgnc_symbol').loc[keep, 'NE-like']
    r = {}
    for s in logx.columns:
        v = logx.loc[keep, s].values.astype(float)
        ok = ~np.isnan(v)
        r[s] = np.corrcoef(v[ok], c.values[ok])[0, 1]
    return pd.Series(r), inside


banner('Bước 17 — HER2 và B7-H3')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
out = {}

for name, X, cl, Sc in [('TCGA', d['tlog_sym'], d['t_cls'], r['TCGA']['scores']),
                        ('IMvigor210', d['ilog'], d['i_cls'], r['IMvigor210']['scores'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cl = cl.copy(); cl.index = cl.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    non = [s for s in X.columns if cl['consensusClass'].get(s) != 'NE-like']
    ne = [s for s in X.columns if cl['consensusClass'].get(s) == 'NE-like']
    A = z(progression_score(X))[non]
    B, inside = ne_centroid_cor(X)
    B = z(B)[non]
    prolif, bl, caf = proliferation(Sc)[non], basal_luminal(Sc)[non], rank_score(X, CAF)[non]
    q = quintiles(A)
    print(f'\n{"="*78}\n{name}  (không-NE n={len(non)}, NE-like n={len(ne)})')
    if name == 'TCGA':
        print(f'  gen đích nằm trong tâm đồng thuận (đã loại trước khi tính trục B): {inside}')
    print(f'\n{"đích":15s}{"Q1":>7s}{"Q5":>7s}{"NE-like":>9s}{"beta trục A":>22s}{"beta trục B":>22s}')
    for lab, al in NEW.items():
        g = first_present(X, al)
        if g is None:
            print(f'{lab:15s} KHÔNG CÓ GEN trong cohort này')
            continue
        v = gene_z(X, g)
        df = pd.DataFrame({'y': v[non], 'A': A, 'B': B, 'prolif': prolif,
                           'bl': bl, 'caf': caf}).dropna()
        ma = sm.OLS(df.y, sm.add_constant(df[['A', 'prolif', 'bl', 'caf']])).fit()
        mb = sm.OLS(df.y, sm.add_constant(df[['B', 'prolif', 'bl', 'caf']])).fit()
        la, ha = ma.conf_int().loc['A']
        lb, hb = mb.conf_int().loc['B']
        q1 = float(v[non][q == 'Q1'].mean()); q5 = float(v[non][q == 'Q5'].mean())
        nev = float(v[ne].mean()) if ne else np.nan
        print(f'{lab:15s}{q1:+7.2f}{q5:+7.2f}{nev:+9.2f}'
              f'{ma.params["A"]:+9.2f} ({la:+.2f},{ha:+.2f})'
              f'{mb.params["B"]:+9.2f} ({lb:+.2f},{hb:+.2f})')
        out.setdefault(name, {})[lab] = dict(
            gene=g, Q1=round(q1, 2), Q5=round(q5, 2), NE_like=round(nev, 2),
            A=round(float(ma.params['A']), 2), A_lo=round(float(la), 2), A_hi=round(float(ha), 2),
            B=round(float(mb.params['B']), 2), B_lo=round(float(lb), 2), B_hi=round(float(hb), 2))

json.dump(out, open(f'{OUT}/missing_targets.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/missing_targets.json')

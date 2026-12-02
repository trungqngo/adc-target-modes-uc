"""Bước 31 — TRỤC KIỂU GEN so với TRỤC KIỂU HÌNH, cùng một bộ hiệu chỉnh đúng.

Đây là hình trung tâm của bài mới. Hai trục, cùng cohort, cùng hiệp biến
(tăng sinh + đáy + luminal RIÊNG + mô đệm + chỉ dấu biểu mô):

  trục G (kiểu gen)   thang 50 gen bước 03b, chọn bằng TP53/RB1, không dính NE
  trục P (kiểu hình)  tương quan với tâm NE-like của Kamoun SAU KHI bỏ mọi gen đích
                      (NECTIN4, PVRL4, TACSTD2, SEZ6, ERBB2) -> không vòng tròn

Dự đoán của bài: đích đi theo trục P, không đi theo trục G.
Cũng chạy cho toàn bộ 46 đích ADC có mặt ở cả hai cohort.
"""
import os, sys, json, pickle, numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, REF, LEV, z, rank_score, gene_z, first_present, proliferation,
                 signature, banner, ADC_TARGETS)

EPI = ['EPCAM', 'KRT7', 'KRT8', 'KRT18', 'KRT19', 'CDH1']
HEAD = ['NECTIN4', 'TROP2', 'DLL3', 'SEZ6']
TARG_ALL = {g for v in ADC_TARGETS.values() for g in v}
banner('Bước 31 — trục kiểu gen vs trục kiểu hình')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb')); r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
sig = signature(); print(f'trục G: {len(sig["up"])} lên + {len(sig["dn"])} xuống (bước 03b)')
cent = pd.read_csv(f'{REF}/centroids_consensusMIBC.csv')
drop = sorted(TARG_ALL & set(cent.hgnc_symbol.astype(str)))
print(f'trục P: tâm NE-like sau khi bỏ {len(drop)} gen đích: {", ".join(drop)}')

# bang dich mo rong (lay tu 18_target_atlas neu co, neu khong dung ADC_TARGETS)
try:
    atlas = pd.read_csv(f'{OUT}/target_atlas.csv', index_col=0)
    PANEL = {str(i): [str(i)] for i in atlas.index}
except Exception:
    PANEL = dict(ADC_TARGETS)
PANEL = {**{k: v for k, v in ADC_TARGETS.items()}, **PANEL}

rows = []
for nm, Xm, Sc in [('TCGA', d['tlog_sym'], r['TCGA']['scores']),
                   ('IMvigor210', d['ilog'], r['IMvigor210']['scores'])]:
    Xm = Xm.copy(); Xm.columns = Xm.columns.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    cl = pd.read_csv(f'{OUT}/cls_clean_{nm}.csv', index_col=0)['consensusClass']
    cl.index = cl.index.astype(str)
    nn = [s for s in Xm.columns if cl.get(s) != 'NE-like' and s in Sc.columns]
    # truc G
    G = z(rank_score(Xm, sig['up']) - rank_score(Xm, sig['dn']))
    # truc P: tuong quan voi tam NE-like, bo gen dich
    c = cent[~cent.hgnc_symbol.astype(str).isin(drop)].drop_duplicates('hgnc_symbol')
    keep = [g for g in c.hgnc_symbol.astype(str) if g in Xm.index]
    cc = c.set_index('hgnc_symbol').loc[keep, 'NE-like']
    Pm = pd.Series({s: np.corrcoef(Xm.loc[keep, s].values.astype(float), cc.values)[0, 1]
                    for s in Xm.columns})
    P = z(Pm)
    cov = pd.DataFrame({'prolif': proliferation(Sc)[nn], 'basal': Sc.loc['Basal_squamous', nn],
                        'luminal': Sc.loc['Urothelial_luminal', nn],
                        'stroma': Sc.loc['Pan-F-TBRS (CAF TGFb)', nn],
                        'epi': rank_score(Xm, EPI)[nn]})
    print(f'\n{nm}: không-NE n={len(nn)}, {len(keep)} gen tâm | r(G,P) = '
          f'{np.corrcoef(G[nn], P[nn])[0, 1]:+.3f}')
    print(f'{"đích":10s} {"trục G (kiểu gen)":>24s} {"trục P (kiểu hình)":>24s}')
    for t, al in PANEL.items():
        g = first_present(Xm, al if isinstance(al, list) else [al])
        if g is None: continue
        tv = gene_z(Xm, g)
        res = {}
        for lab, ax in [('G', G), ('P', P)]:
            df = pd.concat([tv[nn].rename('y'), ax[nn].rename('x'), cov], axis=1).dropna()
            m = sm.OLS(df.y, sm.add_constant(df.drop(columns='y'))).fit()
            ci = m.conf_int().loc['x']
            res[lab] = (float(m.params['x']), float(ci[0]), float(ci[1]), float(m.pvalues['x']))
        rows.append(dict(cohort=nm, target=t, gene=g,
                         bG=res['G'][0], gLo=res['G'][1], gHi=res['G'][2], pG=res['G'][3],
                         bP=res['P'][0], pLo=res['P'][1], pHi=res['P'][2], pP=res['P'][3]))
        if t in HEAD:
            a, b = res['G'], res['P']
            print(f'{t:10s} {a[0]:+.3f} ({a[1]:+.3f},{a[2]:+.3f}) p={a[3]:<7.1g} '
                  f'{b[0]:+.3f} ({b[1]:+.3f},{b[2]:+.3f}) p={b[3]:.1g}')

T = pd.DataFrame(rows)
for lab in ['G', 'P']:
    T[f'fdr{lab}'] = np.nan
    for nm in T.cohort.unique():
        i = T.cohort == nm
        T.loc[i, f'fdr{lab}'] = multipletests(T.loc[i, f'p{lab}'], method='fdr_bh')[1]
T.to_csv(f'{OUT}/axis_contrast.csv', index=False)

print('\n=== TỔNG: trong bao nhiêu đích, trục nào có tác động lặp lại ở CẢ HAI cohort? ===')
piv = T.pivot_table(index='target', columns='cohort',
                    values=['bG', 'fdrG', 'bP', 'fdrP'])
tg = [t for t in piv.index
      if all(piv.loc[t, ('fdrG', c)] < 0.05 for c in ['TCGA', 'IMvigor210'])
      and np.sign(piv.loc[t, ('bG', 'TCGA')]) == np.sign(piv.loc[t, ('bG', 'IMvigor210')])]
tp = [t for t in piv.index
      if all(piv.loc[t, ('fdrP', c)] < 0.05 for c in ['TCGA', 'IMvigor210'])
      and np.sign(piv.loc[t, ('bP', 'TCGA')]) == np.sign(piv.loc[t, ('bP', 'IMvigor210')])]
n = len(piv)
print(f'  {n} đích có mặt ở cả hai cohort')
print(f'  trục G (kiểu gen) : {len(tg)}/{n} đích lặp lại  -> {", ".join(sorted(tg)) or "không có"}')
print(f'  trục P (kiểu hình): {len(tp)}/{n} đích lặp lại  -> {", ".join(sorted(tp))}')
json.dump({'n_targets': int(n), 'replicated_genotype_axis': sorted(tg),
           'replicated_phenotype_axis': sorted(tp), 'dropped_from_centroid': drop},
          open(f'{OUT}/axis_contrast.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/axis_contrast.csv và .json')

"""Bước 26 — điểm cuối NE-like là BƯỚC NHẢY hay là đầu của một dốc?

Bước 25 cho: dọc thang TP53/RB1 (trong khối u không-NE, đã hiệu chỉnh luminal
riêng) KHÔNG đích nào có dốc lặp lại ở cả hai cohort. Nhưng nhóm NE-like lệch
2-5 SD ở cả bốn đích, ở cả hai cohort.

Nếu NE-like chỉ là "đầu xa của dốc" thì khối u không-NE có thang CAO NHẤT phải
nằm giữa đường. Bước này kiểm: ghép cặp NE-like với khối u không-NE có CÙNG điểm
thang, rồi xem hiệu còn lại. Nếu còn nguyên -> bước nhảy, không phải dốc.
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, z, rank_score, gene_z, first_present, proliferation, banner,
                 match_by_proliferation)

EPI = ['EPCAM', 'KRT7', 'KRT8', 'KRT18', 'KRT19', 'CDH1']
TAR = {'NECTIN-4': ['NECTIN4', 'PVRL4'], 'TROP-2': ['TACSTD2'], 'DLL3': ['DLL3'], 'SEZ6': ['SEZ6']}
banner('Bước 26 — bước nhảy tại NE-like, không phải dốc')
sig = json.load(open(f'{OUT}/_sig_clean_D.json')); UP, DN = sig['up'], sig['dn']
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb')); r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
R = {}

for name, Xm, clsm, Sc in [('TCGA', d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores']),
                           ('IMvigor210', d['ilog'], d['i_cls']['consensusClass'],
                            r['IMvigor210']['scores'])]:
    Xm = Xm.copy(); Xm.columns = Xm.columns.astype(str)
    clsm = clsm.copy(); clsm.index = clsm.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    nn = [s for s in Xm.columns if clsm.get(s) != 'NE-like' and s in Sc.columns]
    ne = [s for s in Xm.columns if clsm.get(s) == 'NE-like']
    y = z(rank_score(Xm, UP) - rank_score(Xm, DN))
    print(f'\n{name}: NE-like n={len(ne)}, không-NE n={len(nn)}')
    print(f'  thang: NE-like trung bình {y[ne].mean():+.2f}  |  '
          f'không-NE trung bình {y[nn].mean():+.2f}, cao nhất {y[nn].max():+.2f}')
    nhi = y[nn].sort_values().index[-30:]
    print(f'  -> 30 khối u không-NE thang cao nhất: trung bình {y[nhi].mean():+.2f} '
          f'({"CAO HƠN" if y[nhi].mean() > y[ne].mean() else "thấp hơn"} NE-like)')
    # ghép cặp theo CHÍNH điểm thang
    ctl = match_by_proliferation(y[ne].values, y[nn], k=5)
    print(f'  ghép cặp theo điểm thang: {len(ctl)} đối chứng, thang trung bình '
          f'{y[ctl].mean():+.2f} vs NE-like {y[ne].mean():+.2f} '
          f'(lệch {abs(y[ctl].mean() - y[ne].mean()):.2f} SD)')
    cov = pd.DataFrame({'prolif': proliferation(Sc), 'basal': Sc.loc['Basal_squamous'],
                        'luminal': Sc.loc['Urothelial_luminal'],
                        'stroma': Sc.loc['Pan-F-TBRS (CAF TGFb)'], 'epi': rank_score(Xm, EPI)})
    row = {}
    for t, al in TAR.items():
        g = first_present(Xm, al)
        if g is None: continue
        tv = gene_z(Xm, g)
        d_match = float(tv[ne].mean() - tv[ctl].mean())
        pm = float(stats.mannwhitneyu(tv[ne].dropna(), tv[ctl].dropna()).pvalue)
        # hiệu NE vs toàn bộ không-NE, hiệu chỉnh đầy đủ (gồm chỉ dấu biểu mô)
        idx = [s for s in nn + ne if s in cov.index]
        df = pd.concat([tv[idx].rename('t'), pd.Series({s: int(s in ne) for s in idx}, name='ne'),
                        cov.loc[idx]], axis=1).dropna()
        m = sm.OLS(df.t, sm.add_constant(df.drop(columns='t'))).fit()
        ci = m.conf_int().loc['ne']
        row[t] = dict(diff_matched=d_match, p_matched=pm, beta_adj=float(m.params['ne']),
                      lo=float(ci[0]), hi=float(ci[1]), p_adj=float(m.pvalues['ne']))
        print(f'    {t:9s} ghép theo thang {d_match:+.2f} SD (p={pm:.1g}) | '
              f'hiệu chỉnh đủ (+biểu mô) {m.params["ne"]:+.2f} '
              f'({ci[0]:+.2f},{ci[1]:+.2f}) p={m.pvalues["ne"]:.1g}')
    R[name] = row

print('\n--- kết luận: bốn đích, hai cohort, ghép cặp theo CÙNG điểm thang ---')
for t in TAR:
    a, b = R['TCGA'].get(t), R['IMvigor210'].get(t)
    if not a or not b: continue
    rep = np.sign(a['beta_adj']) == np.sign(b['beta_adj']) and \
          (a['lo'] > 0) == (a['hi'] > 0) and (b['lo'] > 0) == (b['hi'] > 0)
    print(f'  {t:9s} TCGA {a["beta_adj"]:+.2f} ({a["lo"]:+.2f},{a["hi"]:+.2f})  '
          f'IMvigor {b["beta_adj"]:+.2f} ({b["lo"]:+.2f},{b["hi"]:+.2f})  '
          f'-> {"LẶP LẠI" if rep else "không lặp lại"}')
json.dump(R, open(f'{OUT}/discontinuity.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/discontinuity.json')

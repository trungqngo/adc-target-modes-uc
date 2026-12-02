"""Bước 22 — 65 chương trình gen DỌC TRỤC, không phải ở điểm cuối.

Câu hỏi chưa ai hỏi trong bài: các chương trình (nhất là miễn dịch) có biến đổi
DỌC thang TP53/RB1 trong nhóm u KHÔNG-NE hay chỉ xuất hiện ở điểm cuối NE-like?
Bước 07 chỉ so NE-like với phần còn lại (có/không ghép tăng sinh) — đó là điểm cuối.

Hiệu chỉnh giống hệt mô hình đích: tăng sinh, trục đáy-luminal, CAF.
Chương trình nào BẢN THÂN là biến hiệu chỉnh thì được đánh dấu là vòng tròn.

Đầu ra: out/immune_axis.csv
"""
import os, sys, pickle, numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, CAF, z, rank_score, proliferation, basal_luminal,
                 progression_score, quintiles, banner)

CIRCULAR = {'HALLMARK_E2F_TARGETS', 'HALLMARK_G2M_CHECKPOINT', 'TP53/RB1-loss_E2F',
            'Basal_squamous', 'Urothelial_luminal', 'Pan-F-TBRS (CAF TGFb)'}

banner('Bước 22 — 65 chương trình dọc trục TP53/RB1')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
rows = []

for name, X, cls, Sc in [('TCGA', d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores']),
                         ('IMvigor210', d['ilog'], d['i_cls']['consensusClass'], r['IMvigor210']['scores'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cls = cls.copy(); cls.index = cls.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    non = [s for s in X.columns if cls.get(s) != 'NE-like']
    ne = [s for s in X.columns if cls.get(s) == 'NE-like']
    prog = progression_score(X)
    prolif = proliferation(Sc)[non]
    bl = basal_luminal(Sc)[non]
    caf = rank_score(X, CAF)[non]
    q = quintiles(prog[non])
    print(f'\n--- {name}  (không-NE n={len(non)}, NE-like n={len(ne)})')
    for p in Sc.index:
        y = z(Sc.loc[p])
        df = pd.DataFrame({'y': y[non], 'prog': prog[non],
                           'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
        if len(df) < 50:
            continue
        m = sm.OLS(df.y, sm.add_constant(df[['prog', 'prolif', 'bl', 'caf']])).fit()
        lo, hi = m.conf_int().loc['prog']
        qs = [float(y[non][q == k].mean()) for k in ['Q1', 'Q2', 'Q3', 'Q4', 'Q5']]
        rows.append(dict(cohort=name, program=p,
                         beta=float(m.params['prog']), lo=float(lo), hi=float(hi),
                         p=float(m.pvalues['prog']),
                         Q1=qs[0], Q5=qs[4],
                         NE_like=float(y[ne].mean()) if ne else np.nan,
                         circular=p in CIRCULAR))

T = pd.DataFrame(rows)
T['fdr'] = T.groupby('cohort')['p'].transform(lambda x: multipletests(x, method='fdr_bh')[1])
T.to_csv(f'{OUT}/immune_axis.csv', index=False)

# ---- chỉ nhận khi lặp lại ở CẢ HAI cohort: cùng dấu và fdr<0,05 ----
P = T.pivot_table(index='program', columns='cohort',
                  values=['beta', 'fdr', 'NE_like'])
both = [p for p in P.index if not P.loc[p].isna().any()]
rep = []
for p in both:
    b = [P.loc[p, ('beta', c)] for c in ['TCGA', 'IMvigor210']]
    f = [P.loc[p, ('fdr', c)] for c in ['TCGA', 'IMvigor210']]
    if all(x < 0.05 for x in f) and (all(x > 0 for x in b) or all(x < 0 for x in b)):
        rep.append(p)

IMM = ['TNFA', 'INTERFERON', 'INFLAMMATORY', 'IL2', 'IL6', 'COMPLEMENT',
       'ALLOGRAFT', 'CD8']
print('\n' + '=' * 84)
print('MIỄN DỊCH DỌC TRỤC — beta trên mỗi 1 SD thang, trong u KHÔNG-NE')
print('(đã hiệu chỉnh tăng sinh, đáy-luminal, CAF)')
print('=' * 84)
print(f'{"chương trình":36s}{"TCGA beta (95% CI)":>26s}{"IMv beta (95% CI)":>26s}  lặp')
for p in sorted(both):
    if not any(k in p.upper() for k in IMM):
        continue
    t = T[(T.cohort == 'TCGA') & (T.program == p)].iloc[0]
    i = T[(T.cohort == 'IMvigor210') & (T.program == p)].iloc[0]
    mark = 'CÓ' if p in rep else '--'
    print(f'{p[:36]:36s}{t.beta:+8.2f} ({t.lo:+.2f},{t.hi:+.2f}){i.beta:+10.2f} '
          f'({i.lo:+.2f},{i.hi:+.2f})  {mark}')

print('\n--- để so sánh, 8 chương trình đổi mạnh nhất dọc trục (lặp ở cả hai, '
      'bỏ biến vòng tròn) ---')
sub = T[(T.cohort == 'TCGA') & (T.program.isin(rep)) & (~T.circular)]
for _, t in sub.reindex(sub.beta.abs().sort_values(ascending=False).index).head(8).iterrows():
    i = T[(T.cohort == 'IMvigor210') & (T.program == t.program)].iloc[0]
    print(f'{t.program[:40]:40s} T {t.beta:+5.2f}  I {i.beta:+5.2f}   '
          f'NE-like T {t.NE_like:+5.2f}')
print(f'\n-> {len(rep)} / {len(both)} chương trình lặp lại ở cả hai cohort')
print(f'-> đã lưu {OUT}/immune_axis.csv')

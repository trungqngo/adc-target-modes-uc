"""Bước 16 — nhịp một có phải là EMT?

EMT là cách giải thích sẵn có cho việc mất bản sắc biểu mô trong ung thư xâm nhập.
Nếu mức giảm NECTIN-4 và TROP-2 chỉ là EMT thì nó không mới. Ba phép:

  [1] EMT tương quan bao nhiêu với thang, với trục đáy-luminal, với CAF?
      (EMT trên RNA toàn khối rất dễ bị nhiễm mô đệm — phải xem trước)
  [2] thêm EMT vào mô hình đích: hệ số của thang có sống không?
  [3] đối đầu: thang so với EMT trong cùng mô hình
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, ADC_TARGETS, CAF, z, rank_score, gene_z, first_present,
                 progression_score, proliferation, basal_luminal, genesets, banner)

banner('Bước 16 — EMT')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
G = genesets()
EMT = 'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION'
out = {}

for name, X, cl, Sc in [('TCGA', d['tlog_sym'], d['t_cls'], r['TCGA']['scores']),
                        ('IMvigor210', d['ilog'], d['i_cls'], r['IMvigor210']['scores'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cl = cl.copy(); cl.index = cl.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    non = [s for s in X.columns if cl['consensusClass'].get(s) != 'NE-like']
    ne = [s for s in X.columns if cl['consensusClass'].get(s) == 'NE-like']
    A = z(progression_score(X))[non]
    emt = z(Sc.loc[EMT])[non] if EMT in Sc.index else z(rank_score(X, G[EMT]))[non]
    prolif, bl, caf = proliferation(Sc)[non], basal_luminal(Sc)[non], rank_score(X, CAF)[non]
    print(f'\n{"="*72}\n{name}  (không-NE n={len(non)})')

    print('\n[1] EMT tương quan với gì')
    print(f'   EMT ~ thang 50 gen      {emt.corr(A):+.2f}')
    print(f'   EMT ~ trục đáy-luminal  {emt.corr(bl):+.2f}')
    print(f'   EMT ~ CAF (mô đệm)      {emt.corr(caf):+.2f}   <- cao thì EMT phần lớn là mô đệm')
    print(f'   EMT ~ tăng sinh         {emt.corr(prolif):+.2f}')
    if ne:
        emt_ne = z(Sc.loc[EMT]) if EMT in Sc.index else z(rank_score(X, G[EMT]))
        print(f'   EMT ở khối u NE-like:   {emt_ne[ne].mean():+.2f} (so với không-NE {emt.mean():+.2f})')

    base = pd.DataFrame({'A': A, 'emt': emt, 'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
    print('\n[2]+[3] ĐÍCH ~ thang, có và không có EMT trong mô hình')
    print(f'   {"đích":9s}{"thang (mô hình bài)":>22s}{"thang (+EMT)":>18s}{"EMT":>20s}')
    for lab in ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3']:
        g_ = first_present(X, ADC_TARGETS[lab])
        if g_ is None:
            continue
        df = base.join(gene_z(X, g_).rename('y'), how='inner').dropna()
        m0 = sm.OLS(df.y, sm.add_constant(df[['A', 'prolif', 'bl', 'caf']])).fit()
        m1 = sm.OLS(df.y, sm.add_constant(df[['A', 'emt', 'prolif', 'bl', 'caf']])).fit()
        c1, ce = m1.conf_int().loc['A'], m1.conf_int().loc['emt']
        print(f'   {lab:9s}{m0.params["A"]:+22.2f}{m1.params["A"]:+10.2f} ({c1[0]:+.2f},{c1[1]:+.2f})'
              f'{m1.params["emt"]:+8.2f} ({ce[0]:+.2f},{ce[1]:+.2f})')
        out.setdefault(name, {})[lab] = dict(
            A_no_emt=round(float(m0.params['A']), 2), A_with_emt=round(float(m1.params['A']), 2),
            A_lo=round(float(c1[0]), 2), A_hi=round(float(c1[1]), 2),
            emt=round(float(m1.params['emt']), 2), emt_lo=round(float(ce[0]), 2),
            emt_hi=round(float(ce[1]), 2))
    out.setdefault(name, {})['cor'] = dict(A=round(float(emt.corr(A)), 2),
                                           bl=round(float(emt.corr(bl)), 2),
                                           caf=round(float(emt.corr(caf)), 2),
                                           prolif=round(float(emt.corr(prolif)), 2))

json.dump(out, open(f'{OUT}/emt_check.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/emt_check.json')

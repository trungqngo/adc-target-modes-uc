"""Bước 15 — đối đầu trực tiếp: thang 50 gen so với tâm NE-like đồng thuận.

Câu hỏi: nếu đặt CẢ HAI trục vào cùng một mô hình, trục nào còn mang được hiệu ứng?
Chạy ba phép, vì một trục có thể thắng ở việc này mà thua ở việc khác:

  [1] mức giảm của đích: y ~ A + B + tăng sinh + đáy-luminal + CAF
  [2] độ cộng tuyến (VIF) — nếu quá cao thì phép [1] không đọc được
  [3] neo kiểu gen: thang ~ đồng biến đổi TP53+RB1, A so với B, và cả hai cùng mô hình
      (đây là việc thang 50 gen ĐƯỢC XÂY để làm, nên là phép thử công bằng với nó)
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor as vif
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, REF, ADC_TARGETS, CAF, z, rank_score, gene_z, first_present,
                 progression_score, proliferation, basal_luminal, banner)

DROP = ['NECTIN4', 'PVRL4', 'TACSTD2', 'SEZ6', 'DLL3']


def ne_centroid_cor(logx):
    cent = pd.read_csv(f'{REF}/centroids_consensusMIBC.csv')
    cent['hgnc_symbol'] = cent['hgnc_symbol'].astype(str)
    cent = cent[~cent.hgnc_symbol.isin(DROP)]
    keep = [g for g in cent.hgnc_symbol if g in logx.index]
    c = cent.drop_duplicates('hgnc_symbol').set_index('hgnc_symbol').loc[keep, 'NE-like']
    r = {}
    for s in logx.columns:
        v = logx.loc[keep, s].values.astype(float)
        ok = ~np.isnan(v)
        r[s] = np.corrcoef(v[ok], c.values[ok])[0, 1]
    return pd.Series(r)


banner('Bước 15 — đối đầu A so với B')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
out = {}

for name, X, cl, Sc, tp53, rb1 in [
        ('TCGA', d['tlog_sym'], d['t_cls'], r['TCGA']['scores'], d['tp53'], d['rb1']),
        ('IMvigor210', d['ilog'], d['i_cls'], r['IMvigor210']['scores'], d['i_tp53'], d['i_rb1'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cl = cl.copy(); cl.index = cl.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    non = [s for s in X.columns if cl['consensusClass'].get(s) != 'NE-like']
    A = z(progression_score(X))[non]
    B = z(ne_centroid_cor(X))[non]
    prolif, bl, caf = proliferation(Sc)[non], basal_luminal(Sc)[non], rank_score(X, CAF)[non]
    base = pd.DataFrame({'A': A, 'B': B, 'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
    print(f'\n{"="*74}\n{name}  (không-NE n={len(base)})   r(A,B) = {base.A.corr(base.B):+.2f}')

    print('\n[2] VIF (trên 5 là đáng lo, trên 10 là không đọc được)')
    Z = sm.add_constant(base[['A', 'B', 'prolif', 'bl', 'caf']])
    print('   ' + '  '.join(f'{c} {vif(Z.values, i):.1f}'
                            for i, c in enumerate(Z.columns) if c != 'const'))

    print('\n[1] MỨC GIẢM CỦA ĐÍCH — cả hai trục trong một mô hình')
    print(f'   {"đích":9s}{"A (thang bài)":>24s}{"B (tâm đồng thuận)":>26s}   kết luận')
    for lab in ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3']:
        g = first_present(X, ADC_TARGETS[lab])
        if g is None:
            continue
        df = base.join(gene_z(X, g).rename('y'), how='inner').dropna()
        m = sm.OLS(df.y, sm.add_constant(df[['A', 'B', 'prolif', 'bl', 'caf']])).fit()
        ca, cb = m.conf_int().loc['A'], m.conf_int().loc['B']
        aw = not (ca[0] <= 0 <= ca[1])
        bw = not (cb[0] <= 0 <= cb[1])
        verdict = ('cả hai' if aw and bw else 'chỉ A' if aw else 'chỉ B' if bw else 'không trục nào')
        print(f'   {lab:9s}{m.params["A"]:+8.2f} ({ca[0]:+.2f},{ca[1]:+.2f}){m.params["B"]:+10.2f} '
              f'({cb[0]:+.2f},{cb[1]:+.2f})   {verdict}')
        out.setdefault(name, {}).setdefault('targets', {})[lab] = dict(
            A=round(float(m.params['A']), 2), A_lo=round(float(ca[0]), 2), A_hi=round(float(ca[1]), 2),
            B=round(float(m.params['B']), 2), B_lo=round(float(cb[0]), 2), B_hi=round(float(cb[1]), 2),
            verdict=verdict)

    print('\n[3] NEO KIỂU GEN — trục nào đáp ứng đồng biến đổi TP53+RB1?')
    co = ((tp53.reindex(base.index).fillna(0) > 0) &
          (rb1.reindex(base.index).fillna(0) > 0)).astype(int)
    g = base.assign(co=co).dropna()
    print(f'   n = {len(g)}, số đồng biến đổi = {int(g.co.sum())}')
    for lab, cols in [('A một mình', ['co', 'prolif', 'bl']),
                      ('B một mình', ['co', 'prolif', 'bl'])]:
        y = g.A if lab.startswith('A') else g.B
        m = sm.OLS(y, sm.add_constant(g[cols])).fit()
        lo, hi = m.conf_int().loc['co']
        print(f'   {lab:14s} beta cho kiểu gen {m.params["co"]:+.2f} ({lo:+.2f},{hi:+.2f}) '
              f'p {m.pvalues["co"]:.3g}')
        out.setdefault(name, {}).setdefault('genotype', {})[lab] = dict(
            beta=round(float(m.params['co']), 2), lo=round(float(lo), 2),
            hi=round(float(hi), 2), p=float(m.pvalues['co']))

json.dump(out, open(f'{OUT}/head_to_head.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/head_to_head.json')

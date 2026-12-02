"""Bước 21 — mức mòn của đích có phải chỉ là trục đáy-luminal không?

Phản biện dễ hỏi nhất: "ai cũng biết u basal có ít NECTIN-4; anh phát hiện lại
trục luminal". Bài đã hiệu chỉnh trục đáy-luminal trong mọi mô hình, nhưng chưa
bao giờ cho thấy hiệu chỉnh đó lấy đi bao nhiêu. Thang bậc mô hình dưới đây cho
thấy chính xác điều đó.

  M1  y ~ thang                      (thô)
  M2  + tăng sinh
  M3  + trục đáy-luminal             <- bước quyết định
  M4  + CAF                          (mô hình của bài)

Kèm: beta của CHÍNH trục đáy-luminal lên từng đích, để so độ lớn.
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, ADC_TARGETS, CAF, z, rank_score, gene_z, first_present,
                 progression_score, proliferation, basal_luminal, banner)

banner('Bước 21 — thang bậc hiệu chỉnh trục đáy-luminal')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
out = {}

for name, X, cl, Sc in [('TCGA', d['tlog_sym'], d['t_cls'], r['TCGA']['scores']),
                        ('IMvigor210', d['ilog'], d['i_cls'], r['IMvigor210']['scores'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cl = cl.copy(); cl.index = cl.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    non = [s for s in X.columns if cl['consensusClass'].get(s) != 'NE-like']
    sc = z(progression_score(X))[non]
    pr, bl, cf = proliferation(Sc)[non], basal_luminal(Sc)[non], rank_score(X, CAF)[non]
    print(f'\n{"="*76}\n{name}  (không-NE n={len(non)})')
    print(f'  tương quan thang với trục đáy-luminal: {sc.corr(bl):+.2f}')
    print(f'  tương quan thang với tăng sinh      : {sc.corr(pr):+.2f}')
    print(f'\n  {"đích":9s}{"M1 thô":>12s}{"M2 +tăng sinh":>15s}{"M3 +đáy-luminal":>17s}'
          f'{"M4 +CAF":>12s}{"còn lại":>9s}{"β của đáy-luminal":>19s}')
    for lab in ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3']:
        g = first_present(X, ADC_TARGETS[lab])
        if g is None:
            continue
        df = pd.DataFrame({'y': gene_z(X, g)[non], 'sc': sc, 'pr': pr,
                           'bl': bl, 'cf': cf}).dropna()
        b = []
        for cols in [['sc'], ['sc', 'pr'], ['sc', 'pr', 'bl'], ['sc', 'pr', 'bl', 'cf']]:
            m = sm.OLS(df.y, sm.add_constant(df[cols])).fit()
            b.append(float(m.params['sc']))
        m4 = sm.OLS(df.y, sm.add_constant(df[['sc', 'pr', 'bl', 'cf']])).fit()
        lo, hi = m4.conf_int().loc['sc']
        keep = b[3] / b[0] * 100 if b[0] != 0 else np.nan
        print(f'  {lab:9s}{b[0]:+12.2f}{b[1]:+15.2f}{b[2]:+17.2f}'
              f'{b[3]:+8.2f} ({lo:+.2f},{hi:+.2f}){keep:8.0f}%'
              f'{m4.params["bl"]:+19.2f}')
        out.setdefault(name, {})[lab] = dict(
            M1=round(b[0], 2), M2=round(b[1], 2), M3=round(b[2], 2), M4=round(b[3], 2),
            lo=round(float(lo), 2), hi=round(float(hi), 2), keep_pct=round(float(keep)),
            bl_beta=round(float(m4.params['bl']), 2))
    out.setdefault(name, {})['cor_sc_bl'] = round(float(sc.corr(bl)), 2)

json.dump(out, open(f'{OUT}/bl_ladder.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/bl_ladder.json')
print('\nĐỌC: "còn lại" = phần của hệ số thô còn sống sau khi trừ cả ba biến.')
print('Nếu con số đó lớn thì mức mòn KHÔNG phải trục đáy-luminal đội lốt.')

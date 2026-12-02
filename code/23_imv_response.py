"""Bước 23 — thang TP53/RB1 có dự báo đáp ứng atezolizumab không?

Bước 22 cho thấy các chương trình miễn dịch TĂNG dọc trục trong u không-NE.
Nếu đúng, u điểm cao phải đáp ứng ức chế điểm kiểm soát tốt hơn. IMvigor210 là
thử nghiệm atezolizumab nên có dữ liệu đáp ứng mRECIST và sống còn — đây là
phép thử trực tiếp, không phải suy luận.

Hiệu chỉnh giống mô hình đích: tăng sinh, trục đáy-luminal, CAF.
Chỉ dùng u KHÔNG-NE, như mọi phân tích dọc trục khác của bài.

Đầu ra: out/imv_response.json
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, DATA, CAF, z, rank_score, proliferation, basal_luminal,
                 progression_score, quintiles, banner)

banner('Bước 23 — thang và đáp ứng atezolizumab (IMvigor210)')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))

X = d['ilog'].copy(); X.columns = X.columns.astype(str)
cls = d['i_cls']['consensusClass'].copy(); cls.index = cls.index.astype(str)
Sc = r['IMvigor210']['scores'].copy(); Sc.columns = Sc.columns.astype(str)

S = pd.read_csv("/home/claude/data/imv/data_clinical_sample.txt", sep='\t', comment='#')
S['SAMPLE_ID'] = S.SAMPLE_ID.astype(str)
S = S.set_index('SAMPLE_ID')
print('phân bố RESPONSE thô:')
print(S.RESPONSE.value_counts(dropna=False).to_string())

non = [s for s in X.columns if cls.get(s) != 'NE-like']
prog = progression_score(X)
prolif = proliferation(Sc)
bl = basal_luminal(Sc)
caf = rank_score(X, CAF)

# mRECIST: CR/PR = đáp ứng; SD/PD = không. NE (not evaluable) bị loại.
resp_map = {'Complete Response': 1, 'Partial Response': 1,
             'Stable Disease': 0, 'Progressive Disease': 0}
S['resp'] = S.RESPONSE.map(resp_map)

df = pd.DataFrame({'prog': prog, 'prolif': prolif, 'bl': bl, 'caf': caf}).loc[
    [s for s in non if s in prog.index]]
df = df.join(S[['resp']], how='inner').dropna()
df['resp'] = df.resp.astype(int)
print(f'\nu không-NE có đáp ứng đánh giá được: n = {len(df)} '
      f'({int(df.resp.sum())} đáp ứng, {int((1-df.resp).sum())} không)')

out = {'n': int(len(df)), 'n_resp': int(df.resp.sum())}

# ---- 1. thang ở người đáp ứng vs không ----
a = df.prog[df.resp == 1]; b = df.prog[df.resp == 0]
u, pu = stats.mannwhitneyu(a, b)
print(f'\nthang trung bình: đáp ứng {a.mean():+.2f} (n={len(a)})  '
      f'không đáp ứng {b.mean():+.2f} (n={len(b)})   Mann-Whitney p = {pu:.3f}')
out['mean_resp'] = float(a.mean()); out['mean_nonresp'] = float(b.mean())
out['mannwhitney_p'] = float(pu)

# ---- 2. hồi quy logistic, thô và có hiệu chỉnh ----
for lab, cols in [('thô', ['prog']),
                  ('có hiệu chỉnh', ['prog', 'prolif', 'bl', 'caf'])]:
    m = sm.Logit(df.resp, sm.add_constant(df[cols])).fit(disp=0)
    b_, lo, hi = m.params['prog'], *m.conf_int().loc['prog']
    print(f'{lab:16s} OR mỗi 1 SD thang = {np.exp(b_):.2f} '
          f'({np.exp(lo):.2f}–{np.exp(hi):.2f})   p = {m.pvalues["prog"]:.3f}')
    out[f'OR_{lab.replace(" ", "_")}'] = [round(float(np.exp(b_)), 3),
                                          round(float(np.exp(lo)), 3),
                                          round(float(np.exp(hi)), 3),
                                          float(m.pvalues['prog'])]

# ---- 3. tỷ lệ đáp ứng theo ngũ phân vị ----
q = quintiles(df.prog)
print('\ntỷ lệ đáp ứng theo ngũ phân vị thang:')
rates = {}
for k in ['Q1', 'Q2', 'Q3', 'Q4', 'Q5']:
    sel = df[q == k]
    rates[k] = [int(sel.resp.sum()), int(len(sel)),
                round(float(sel.resp.mean() * 100), 1)]
    print(f'  {k}  {sel.resp.sum():2d}/{len(sel):2d}  {sel.resp.mean()*100:5.1f}%')
out['quintile_rates'] = rates

json.dump(out, open(f'{OUT}/imv_response.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/imv_response.json')

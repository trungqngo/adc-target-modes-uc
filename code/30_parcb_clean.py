"""Bước 30 — PARCB: cùng một kiểu gen, kiểu hình phân kỳ. Phép thử trực tiếp nhất.

PARCB (GSE240057) biến đổi tế bào đáy người bằng một bộ cố định: cMYC, BCL2,
shPTEN, shRB1, shTP53. Nghĩa là TP53 và RB1 ĐÃ bị tắt từ mốc đầu tiên ở MỌI mẫu.
Nếu mất TP53/RB1 là nguyên nhân mất đích ADC thì đích phải đổi ngay từ mốc đầu.
Nếu đích chỉ đổi khi danh tính thần kinh nội tiết xuất hiện muộn hơn thì kiểu gen
KHÔNG đủ -- đúng như kết quả ở TCGA.

Dấu ấn NE dùng ở đây KHÔNG chứa gen đích nào (SEZ6, DLL3 bị loại) để tránh vòng tròn.
Hạn chế phải ghi trong bài: đây là tế bào đáy TIỀN LIỆT TUYẾN, không phải niệu mạc.
"""
import os, sys, json, numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import DATA, OUT, ADC_TARGETS, z, rank_score, gene_z, first_present, banner

NE_PURE = ['CHGA', 'CHGB', 'SYP', 'INSM1', 'ASCL1', 'NCAM1', 'SOX2']   # khong co SEZ6/DLL3
TAR = ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3']
banner('Bước 30 — PARCB: kiểu gen cố định, kiểu hình phân kỳ')
X = pd.read_csv(f'{DATA}/parcb/log2_upper.txt.gz', sep='\t', index_col=0)
X = X[~X.index.duplicated()]; X.columns = [c.strip() for c in X.columns]
m = pd.DataFrame({'s': X.columns})
m['donor'] = m.s.str.split('-').str[0]
m['tp'] = m.s.str.extract(r'TP(\d+)').astype(int)
m['ntp'] = m.groupby('donor').tp.transform('count')
m['p'] = (m.groupby('donor').tp.rank(method='first') - 1) / (m.ntp - 1)
m['stage'] = pd.cut(m.p, [-.001, .0001, 1/3, 2/3, 1.001],
                    labels=['baseline', 'early', 'transitional', 'late'])
ne = z(rank_score(X, NE_PURE)); m['nescore'] = m.s.map(ne)
print(f'{X.shape[0]} gen x {X.shape[1]} mẫu, {m.donor.nunique()} người hiến')
print(f'  mẫu theo giai đoạn: {dict(m.stage.value_counts().sort_index())}')
print(f'  điểm NE theo giai đoạn: ' +
      ', '.join(f'{k} {v:+.2f}' for k, v in m.groupby('stage', observed=True)['nescore'].mean().items()))

R = {}
print('\n[1] Đích theo giai đoạn (z trên 55 mẫu). Kiểu gen đã tắt ở MỌI giai đoạn.')
for t in TAR:
    g = first_present(X, ADC_TARGETS.get(t, [t]))
    if g is None:
        print(f'  {t}: không có'); continue
    m[t] = m.s.map(gene_z(X, g))
    mu = m.groupby('stage', observed=True)[t].mean()
    print(f'  {t:8s} ' + '  '.join(f'{k} {v:+.2f}' for k, v in mu.items()))
    R[t] = {'by_stage': {k: float(v) for k, v in mu.items()}}

print('\n[2] Phép thử: ở mốc ĐẦU (kiểu gen đã có, NE chưa lên) đích đã đổi chưa?')
base = m[m.stage.isin(['baseline', 'early'])]
late = m[m.stage == 'late']
for t in TAR:
    if t not in m.columns: continue
    d = float(late[t].mean() - base[t].mean())
    p = float(stats.mannwhitneyu(late[t].dropna(), base[t].dropna()).pvalue)
    # trong-người-hiến: đích ~ NE, người hiến là hiệu ứng cố định
    D = pd.get_dummies(m[['donor']], drop_first=True).astype(float)
    D['ne'] = m['nescore'].values
    fit = sm.OLS(m[t].values, sm.add_constant(D)).fit()
    ci = fit.conf_int()[fit.model.exog_names.index('ne')] if False else fit.conf_int().loc['ne']
    print(f'  {t:8s} muộn - (đầu+sớm) {d:+.2f} (p={p:.1g}) | '
          f'theo điểm NE, trong-người-hiến {fit.params["ne"]:+.2f} '
          f'({ci[0]:+.2f},{ci[1]:+.2f}) p={fit.pvalues["ne"]:.1g}')
    R[t].update(late_minus_base=d, p_late=p, beta_ne=float(fit.params['ne']),
                ne_lo=float(ci[0]), ne_hi=float(ci[1]), p_ne=float(fit.pvalues['ne']))

print('\n[3] Người hiến nào thành NE, người nào không? (kiểu gen y hệt nhau)')
dm = m.groupby('donor').agg(ne_max=('nescore', 'max'), ne_min=('nescore', 'min'))
for t in TAR:
    if t in m.columns:
        dm[t] = m.groupby('donor')[t].last() - m.groupby('donor')[t].first()
dm = dm.sort_values('ne_max')
print(dm.round(2).to_string())
hi = dm[dm.ne_max > dm.ne_max.median()].index
lo = dm[dm.ne_max <= dm.ne_max.median()].index
print(f'\n  người hiến NE cao (n={len(hi)}) vs NE thấp (n={len(lo)}), thay đổi đầu->cuối:')
for t in TAR:
    if t not in dm.columns: continue
    print(f'    {t:8s} NE cao {dm.loc[hi, t].mean():+.2f}  |  NE thấp {dm.loc[lo, t].mean():+.2f}')
    R[t]['delta_hiNE'] = float(dm.loc[hi, t].mean()); R[t]['delta_loNE'] = float(dm.loc[lo, t].mean())
json.dump(R, open(f'{OUT}/parcb_clean.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/parcb_clean.json')

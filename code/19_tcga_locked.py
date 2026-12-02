"""Bước 19 — hai yêu cầu của phản biện.

[A] XÂY LẠI SIGNATURE CHỈ TRONG TCGA.
    Tiêu chí hiện tại ở bước 03 buộc gen phải đổi cùng chiều ở nhóm NE-like của
    CẢ HAI cohort, nên IMvigor210 đã tham gia chọn gen trước khi được dùng làm
    cohort kiểm chứng — kiểm chứng vòng tròn. Ở đây bỏ hai điều kiện liên quan
    IMvigor210, khóa danh sách gen và chiều, rồi áp nguyên trạng sang IMvigor210.

[B] TỪNG MẪU NE-LIKE VÀ LOẠI LẦN LƯỢT.
    Trung bình nhóm NE-like dựa trên 6 mẫu. Phải biết giá trị từng mẫu và
    trung bình thay đổi thế nào khi bỏ mẫu cao nhất.
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, ADC_TARGETS, CAF, z, rank_score, gene_z, first_present,
                 proliferation, basal_luminal, signature, banner)

NE_TERMINAL = {'CHGA','CHGB','SYP','INSM1','ENO2','NCAM1','ASCL1','NEUROD1','SCG3','SCG2',
               'DLL3','SEZ6','STMN2','SNAP25','SYT4','VGF','BDNF','CELF4','SOX2'}
GENOTYPE = {'RB1','CDKN2A','TP53','CDKN2B','CDKN2B-AS1'}

banner('Bước 19 — signature khóa từ TCGA, và từng mẫu NE-like')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
X, cls, S = d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores']
non = [s for s in d['t_samples'] if cls.get(s) != 'NE-like']
co = (d['tp53'][non] & d['rb1'][non]).astype(int)
print(f'TCGA: {len(d["t_samples"])} mẫu -> {len(d["tp53"])} có dữ liệu đột biến '
      f'-> trừ {sum(1 for s in d["t_samples"] if cls.get(s)=="NE-like")} NE-like = {len(non)} dùng xây thang')

cov = pd.DataFrame({'E2F': S.loc['HALLMARK_E2F_TARGETS', non],
                    'BLaxis': basal_luminal(S)[non],
                    'stroma': S.loc['Pan-F-TBRS (CAF TGFb)', non]})
Xn = X[non]
Xn = Xn[((Xn > 1).mean(axis=1) >= 0.2) & (Xn.std(axis=1) > 0.3)]
D = sm.add_constant(pd.concat([co.rename('co'), cov], axis=1)).astype(float)
Di = np.linalg.inv(D.T.values @ D.values)
B = Xn.values @ D.values @ Di
resid = Xn.values - B @ D.values.T
dfree = D.shape[0] - D.shape[1]
se = np.sqrt((resid ** 2).sum(1) / dfree * Di[1, 1])
t_co = B[:, 1] / se
res = pd.DataFrame({'t_co': t_co, 'p_co': 2 * stats.t.sf(np.abs(t_co), dfree)}, index=Xn.index)
res['fdr_co'] = multipletests(res.p_co, method='fdr_bh')[1]


def ne_lfc(Xa, cl):
    Xa = Xa.copy(); Xa.columns = Xa.columns.astype(str)
    cl = cl.copy(); cl.index = cl.index.astype(str)
    Xa = Xa[(Xa > 1).sum(axis=1) >= 0.1 * Xa.shape[1]]
    ne = [s for s in Xa.columns if cl.get(s) == 'NE-like']
    rest = [s for s in Xa.columns if cl.get(s) != 'NE-like']
    return Xa[ne].mean(1) - Xa[rest].mean(1)


res['lfcNE_T'] = ne_lfc(X, cls)
res = res.dropna(subset=['lfcNE_T'])
# CHỈ TCGA: bỏ hai điều kiện về IMvigor210
sel = res[(res.fdr_co < 0.05) & (res.t_co.abs() >= 3.5)
          & (np.sign(res.lfcNE_T) == np.sign(res.t_co)) & (res.lfcNE_T.abs() >= 0.5)
          & ~res.index.isin(NE_TERMINAL | GENOTYPE)].copy()
up = list(sel[sel.t_co > 0].sort_values('t_co', ascending=False).index[:25])
dn = list(sel[sel.t_co < 0].sort_values('t_co').index[:25])
OLD = signature()
print(f'\n[A] thang KHÓA TỪ TCGA: {len(up)} lên + {len(dn)} xuống')
print(f'    trùng với thang cũ: {len(set(up) & set(OLD["up"]))}/25 lên, '
      f'{len(set(dn) & set(OLD["dn"]))}/25 xuống')
print(f'    gen mới ở nhóm lên : {sorted(set(up) - set(OLD["up"]))}')
print(f'    gen mới ở nhóm xuống: {sorted(set(dn) - set(OLD["dn"]))}')

print('\n[A] HỆ SỐ ĐÍCH với thang khóa từ TCGA, áp nguyên trạng sang IMvigor210')
print(f'    {"đích":9s}{"thang cũ (T/I)":>20s}{"thang khóa TCGA (T/I)":>28s}')
out = {'up': up, 'dn': dn, 'targets': {}}
new = {}
for name, Xa, cl, Sc in [('TCGA', d['tlog_sym'], d['t_cls'], r['TCGA']['scores']),
                         ('IMvigor210', d['ilog'], d['i_cls'], r['IMvigor210']['scores'])]:
    Xa = Xa.copy(); Xa.columns = Xa.columns.astype(str)
    cl = cl.copy(); cl.index = cl.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    nn = [s for s in Xa.columns if cl['consensusClass'].get(s) != 'NE-like']
    P = Xa.rank(axis=0, pct=True)
    sc = z(P.loc[[g for g in up if g in P.index]].mean() - P.loc[[g for g in dn if g in P.index]].mean())[nn]
    pr, bl, cf = proliferation(Sc)[nn], basal_luminal(Sc)[nn], rank_score(Xa, CAF)[nn]
    for lab in ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3']:
        g = first_present(Xa, ADC_TARGETS[lab])
        if g is None: continue
        df = pd.DataFrame({'y': gene_z(Xa, g)[nn], 'sc': sc, 'pr': pr, 'bl': bl, 'cf': cf}).dropna()
        m = sm.OLS(df.y, sm.add_constant(df[['sc', 'pr', 'bl', 'cf']])).fit()
        lo, hi = m.conf_int().loc['sc']
        new[(name, lab)] = (m.params['sc'], lo, hi)
OLDB = {'NECTIN4': (-0.41, -0.41), 'TROP2': (-0.30, -0.30), 'SEZ6': (0.14, 0.12), 'DLL3': (0.04, 0.19)}
for lab in ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3']:
    t, i = new[('TCGA', lab)], new[('IMvigor210', lab)]
    print(f'    {lab:9s}{OLDB[lab][0]:+9.2f} /{OLDB[lab][1]:+6.2f}'
          f'{t[0]:+13.2f} ({t[1]:+.2f},{t[2]:+.2f}) /{i[0]:+6.2f} ({i[1]:+.2f},{i[2]:+.2f})')
    out['targets'][lab] = dict(TCGA=[round(x, 2) for x in t], IMvigor210=[round(x, 2) for x in i])

print('\n[B] TỪNG MẪU NE-LIKE, và trung bình khi LOẠI mẫu cao nhất')
for name, Xa, cl in [('TCGA', d['tlog_sym'], d['t_cls']), ('IMvigor210', d['ilog'], d['i_cls'])]:
    Xa = Xa.copy(); Xa.columns = Xa.columns.astype(str)
    cl = cl.copy(); cl.index = cl.index.astype(str)
    ne = [s for s in Xa.columns if cl['consensusClass'].get(s) == 'NE-like']
    print(f'\n  {name} (n={len(ne)})')
    for lab in ['SEZ6', 'DLL3', 'NECTIN4', 'TROP2']:
        g = first_present(Xa, ADC_TARGETS[lab])
        if g is None: continue
        v = gene_z(Xa, g)[ne].sort_values(ascending=False)
        loo = [float(v.drop(s).mean()) for s in v.index]
        print(f'    {lab:9s} từng mẫu: ' + ' '.join(f'{x:+.2f}' for x in v) +
              f'  | tb {v.mean():+.2f} | loại-1 khoảng {min(loo):+.2f}..{max(loo):+.2f}'
              f' | >0 ở {int((v>0).sum())}/{len(v)}')
        out.setdefault('per_sample', {}).setdefault(name, {})[lab] = dict(
            values=[round(float(x), 2) for x in v], mean=round(float(v.mean()), 2),
            loo_min=round(min(loo), 2), loo_max=round(max(loo), 2),
            n_pos=int((v > 0).sum()))

json.dump(out, open(f'{OUT}/tcga_locked.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/tcga_locked.json')

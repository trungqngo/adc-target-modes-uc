"""Bước 04 — đối đầu với chữ ký NE-like của Chen 2026.

Câu hỏi: module NE-like của họ đo cái gì? Dùng CHÍNH module họ nộp (Table S1):
  MEmidnightblue = module NE-like (3.354 gen)
  MEgreenyellow  = module NE của họ (375 gen, chứa INSM1/SYP/CHGA)  -> ĐỐI CHỨNG NỘI TẠI

Nếu MEmidnightblue tương quan mạnh với tăng sinh mà MEgreenyellow thì không, thì sự
vướng vào tăng sinh là đặc tính của module đó, không phải tạo tác của cách chấm điểm.

Đầu ra: out/chen_headtohead.json
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.metrics import roc_auc_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import REF, OUT, z, rank_score, proliferation, basal_luminal, progression_score, gene_z, banner

banner('Bước 04 — đối đầu Chen 2026')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
CH = json.load(open(f'{REF}/chen2026_modules.json'))
mid, grn = CH['MEmidnightblue'], CH['MEgreenyellow']
def top_mm(X, n=315):
    """Chen không nộp chữ ký 315 gen đã lọc, cũng không nộp vector module membership.
    Dựng lại MM theo đúng định nghĩa WGCNA: tương quan của từng gen với eigengene của
    module (= PC1 của ma trận gen đã chuẩn hoá), rồi lấy 315 gen có |MM| cao nhất."""
    u = [g for g in mid if g in X.index]
    M = X.loc[u]
    M = M.sub(M.mean(1), axis=0).div(M.std(1).replace(0, np.nan), axis=0).dropna()
    _, _, Vt = np.linalg.svd(M.values, full_matrices=False)
    pc = Vt[0]
    if np.corrcoef(pc, M.values.mean(0))[0, 1] < 0:
        pc = -pc
    mmv = np.abs(M.values @ pc) / (np.sqrt((M.values ** 2).sum(1)) * np.sqrt((pc ** 2).sum()))
    return list(M.index[np.argsort(-mmv)][:n])
print(f'MEmidnightblue {len(mid)} gen; MEgreenyellow {len(grn)} gen; '
      f'chồng lấp {len(set(mid) & set(grn))}')


def run(name, X, cls, Sc, tp, rb, top_other):
    X = X.copy(); X.columns = X.columns.astype(str)
    cls = cls.copy(); cls.index = cls.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    tp = tp.copy(); tp.index = tp.index.astype(str)
    rb = rb.copy(); rb.index = rb.index.astype(str)
    non = [s for s in X.columns if cls.get(s) != 'NE-like' and s in tp.index and s in Sc.columns]
    prolif = proliferation(Sc)[non]
    co = (tp[non] & rb[non]).astype(int)
    bl = basal_luminal(Sc)[non]
    scores = {'Chen_MEmidnightblue': rank_score(X, mid)[non],
              'Chen_MEgreenyellow (đối chứng)': rank_score(X, grn)[non],
              'Thước đo 50 gen (bài này)': progression_score(X)[non]}
    # top-315 theo MM dựng ở COHORT KIA rồi áp vào đây -> tránh vòng tròn dựng-và-thử
    # cùng một cohort (dựng và thử cùng chỗ cho rho thấp giả tạo vì PC1 đổi dấu).
    scores['Chen top-315 theo MM (cohort kia)'] = rank_score(X, top_other)[non]
    nect = gene_z(X, 'NECTIN4')
    if nect is None:
        nect = gene_z(X, 'PVRL4')
    out = {}
    print(f'\n--- {name}  (không-NE n={len(non)}, đồng biến đổi n={int(co.sum())})')
    print(f'{"thước đo":34s} {"rho(tăng sinh)":>15s} {"beta(TP53+RB1)":>16s} {"AUC phần dư":>12s} {"beta NECTIN4":>13s}')
    for k, s in scores.items():
        rho = stats.spearmanr(s, prolif, nan_policy='omit')[0]
        df = pd.DataFrame({'y': s, 'co': co, 'prolif': prolif, 'bl': bl}).dropna()
        m = sm.OLS(df.y, sm.add_constant(df[['co', 'prolif', 'bl']])).fit()
        rsd = sm.OLS(df.y, sm.add_constant(df[['prolif']])).fit().resid
        auc = roc_auc_score(df.co.loc[rsd.index], rsd)
        bn = np.nan
        if nect is not None:
            d2 = pd.DataFrame({'y': nect[non], 'x': s, 'prolif': prolif, 'bl': bl}).dropna()
            bn = sm.OLS(d2.y, sm.add_constant(d2[['x', 'prolif', 'bl']])).fit().params['x']
        print(f'{k:34s} {rho:+15.2f} {m.params["co"]:+11.2f} (p {m.pvalues["co"]:.2g}) {auc:12.3f} {bn:+13.2f}')
        out[k] = dict(rho_prolif=float(rho), beta_co=float(m.params['co']),
                      p_co=float(m.pvalues['co']), auc_resid=float(auc),
                      beta_nectin4=None if np.isnan(bn) else float(bn))
    return out


Xi = d['ilog'].copy(); Xi.columns = Xi.columns.astype(str)
TOP_T, TOP_I = top_mm(d['tlog_sym']), top_mm(Xi)
print(f'top-315 theo MM: chồng lấp giữa hai cohort {len(set(TOP_T) & set(TOP_I))}/315')
res = {'n_mid': len(mid), 'n_grn': len(grn),
       'top315_overlap': len(set(TOP_T) & set(TOP_I)),
       'TCGA': run('TCGA', d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores'],
                   d['tp53'], d['rb1'], TOP_I),
       'IMvigor210': run('IMvigor210', Xi, d['i_cls']['consensusClass'],
                         r['IMvigor210']['scores'], d['i_tp53'], d['i_rb1'], TOP_T)}
json.dump(res, open(f'{OUT}/chen_headtohead.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/chen_headtohead.json')
print('\nĐỌC KẾT QUẢ: module NE-like của Chen phải cho rho cao với tăng sinh, beta(TP53+RB1)')
print('về không đáng kể, AUC phần dư quanh 0,5; module NE của chính họ thì rho thấp.')
print('GIỚI HẠN: chữ ký 315 gen đã lọc của họ không nộp thành bảng và vector GS không tái')
print('dựng được, nên ở đây dùng module đầy đủ và bản top-315 theo module membership.')

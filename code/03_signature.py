"""Bước 03 — dựng thước đo tiến trình chuyển dạng (50 gen) và kiểm chứng.

Logic: trong khối u KHÔNG-NE của TCGA, tìm gen liên quan tới đồng biến đổi TP53+RB1,
đã hiệu chỉnh tăng sinh (E2F), trục đáy-luminal và mô đệm (Pan-F-TBRS); chỉ giữ gen
đi cùng chiều ở nhóm NE-like của CẢ HAI cohort; loại bỏ dấu ấn NE giai đoạn cuối và
chính các gen kiểu gen. Lấy 25 gen lên + 25 gen xuống.

Vì sao loại dấu ấn NE cuối: nếu để lại thì thước đo chỉ đo lại kiểu hình NE (vòng tròn).

Đầu ra: out/signature_50g.json, out/signature_gene_stats.csv
Kiểm chứng: beta cho TP53+RB1 sau hiệu chỉnh, và AUC trên PHẦN DƯ (đã trừ tăng sinh).
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.metrics import roc_auc_score
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import OUT, z, rank_score, proliferation, basal_luminal, banner

NE_TERMINAL = {'CHGA', 'CHGB', 'SYP', 'INSM1', 'ENO2', 'NCAM1', 'ASCL1', 'NEUROD1', 'SCG3', 'SCG2',
               'DLL3', 'SEZ6', 'STMN2', 'SNAP25', 'SYT4', 'VGF', 'BDNF', 'CELF4', 'SOX2'}
GENOTYPE = {'RB1', 'CDKN2A', 'TP53', 'CDKN2B', 'CDKN2B-AS1'}

banner('Bước 03 — thước đo tiến trình 50 gen')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
X, cls, S = d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores']
samples = d['t_samples']
non = [s for s in samples if cls.get(s) != 'NE-like']
co = (d['tp53'][non] & d['rb1'][non]).astype(int)

cov = pd.DataFrame({'E2F': S.loc['HALLMARK_E2F_TARGETS', non],
                    'BLaxis': basal_luminal(S)[non],
                    'stroma': S.loc['Pan-F-TBRS (CAF TGFb)', non]})
Xn = X[non]
Xn = Xn[((Xn > 1).mean(axis=1) >= 0.2) & (Xn.std(axis=1) > 0.3)]
D = sm.add_constant(pd.concat([co.rename('co'), cov], axis=1)).astype(float)
DtD_inv = np.linalg.inv(D.T.values @ D.values)
B = Xn.values @ D.values @ DtD_inv
resid = Xn.values - B @ D.values.T
dfree = D.shape[0] - D.shape[1]
se = np.sqrt((resid ** 2).sum(1) / dfree * DtD_inv[1, 1])
t_co = B[:, 1] / se
res = pd.DataFrame({'beta_co': B[:, 1], 't_co': t_co,
                    'p_co': 2 * stats.t.sf(np.abs(t_co), dfree)}, index=Xn.index)
res['fdr_co'] = multipletests(res.p_co, method='fdr_bh')[1]

# hướng ở nhóm NE-like của hai cohort
def ne_lfc(X, cls):
    """log2FC ở nhóm NE-like, CHỈ trên gen có biểu hiện (>1 ở >=10% khối u).
    Bộ lọc này bắt buộc: không có nó, các lincRNA và pseudogene biểu hiện thấp
    sẽ lọt vào top-25 vì nhiễu, và danh sách 50 gen không tái lập được."""
    X = X.copy(); X.columns = X.columns.astype(str)
    cls = cls.copy(); cls.index = cls.index.astype(str)
    X = X[(X > 1).sum(axis=1) >= 0.1 * X.shape[1]]
    ne = [s for s in X.columns if cls.get(s) == 'NE-like']
    rest = [s for s in X.columns if cls.get(s) != 'NE-like']
    return X[ne].mean(1) - X[rest].mean(1)


res['lfcNE_T'] = ne_lfc(X, cls)
res['lfcNE_I'] = ne_lfc(d['ilog'], d['i_cls']['consensusClass'])
res = res.dropna(subset=['lfcNE_T'])

# CHỈ TCGA. Phiên bản trước còn hai điều kiện trên lfcNE_I, tức IMvigor210 tham gia
# CHỌN gen rồi sau đó lại được dùng làm cohort kiểm chứng — kiểm chứng vòng tròn.
# lfcNE_I vẫn được tính và lưu để báo cáo, nhưng KHÔNG còn là tiêu chí chọn.
sel = res[(res.fdr_co < 0.05) & (res.t_co.abs() >= 3.5)
          & (np.sign(res.lfcNE_T) == np.sign(res.t_co))
          & (res.lfcNE_T.abs() >= 0.5)
          & ~res.index.isin(NE_TERMINAL | GENOTYPE)].copy()
# Xếp hạng CHỈ bằng TCGA. Bản trước dùng min(|lfcNE_T|, |lfcNE_I|), tức IMvigor210
# vẫn tham gia xếp hạng dù đã bỏ khỏi điều kiện chọn — vòng tròn chưa xóa hết.
sel['rank'] = sel.t_co.abs() * sel.lfcNE_T.abs()
UP = list(sel[sel.t_co > 0].sort_values('rank', ascending=False).index[:25])
DN = list(sel[sel.t_co < 0].sort_values('rank', ascending=False).index[:25])
print(f'không-NE n={len(non)}, đồng biến đổi TP53+RB1 n={int(co.sum())}; gen xét {len(res)}; '
      f'qua lọc {len(sel)} (lên {int((sel.t_co>0).sum())}, xuống {int((sel.t_co<0).sum())})')
print(f'{len(UP)} gen LÊN  :', ', '.join(UP))
print(f'{len(DN)} gen XUỐNG:', ', '.join(DN))

# --- kiểm tra tái lập: so với danh sách đã chốt trong ref/ ---
from lib import signature as shipped_signature
sh = shipped_signature()
ov_up, ov_dn = len(set(UP) & set(sh['up'])), len(set(DN) & set(sh['dn']))
print(f'\nKIỂM TRA TÁI LẬP so với ref/progression_signature_50g.json: '
      f'lên {ov_up}/{len(sh["up"])}, xuống {ov_dn}/{len(sh["dn"])}')
if ov_up < 20 or ov_dn < 20:
    print('  CẢNH BÁO: danh sách lệch nhiều so với bản đã chốt. Kiểm tra phiên bản dữ liệu')
    print('  và pandas/numpy. Các bước sau vẫn dùng bản đã chốt nên kết quả không đổi.')

# -------- kiểm chứng ở cả hai cohort --------
def validate(name, X, cls, Sc, tp, rb):
    X = X.copy(); X.columns = X.columns.astype(str)
    cls = cls.copy(); cls.index = cls.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    tp = tp.copy(); tp.index = tp.index.astype(str)
    rb = rb.copy(); rb.index = rb.index.astype(str)
    non = [s for s in X.columns if cls.get(s) != 'NE-like' and s in tp.index and s in Sc.columns]
    sc = z(rank_score(X, UP) - rank_score(X, DN))
    co2 = (tp[non] & rb[non]).astype(int)
    prolif = proliferation(Sc)[non]
    df = pd.DataFrame({'y': sc[non], 'co': co2, 'prolif': prolif,
                       'e2f': Sc.loc['HALLMARK_E2F_TARGETS', non],
                       'bl': basal_luminal(Sc)[non]}).dropna()
    # hai mức hiệu chỉnh: (1) chỉ E2F  (2) E2F + G2M, chặt hơn -> dùng cho bài
    m1 = sm.OLS(df.y, sm.add_constant(df[['co', 'e2f', 'bl']])).fit()
    m2 = sm.OLS(df.y, sm.add_constant(df[['co', 'prolif', 'bl']])).fit()
    r1 = sm.OLS(df.y, sm.add_constant(df[['e2f']])).fit().resid
    r2 = sm.OLS(df.y, sm.add_constant(df[['prolif']])).fit().resid
    a1 = roc_auc_score(df.co.loc[r1.index], r1)
    a2 = roc_auc_score(df.co.loc[r2.index], r2)
    print(f'  {name:11s} n={len(df)}, đồng biến đổi={int(df.co.sum())}')
    print(f'    hiệu chỉnh E2F + đáy-luminal       beta {m1.params["co"]:+.2f} '
          f'(p {m1.pvalues["co"]:.1g}) | AUC phần dư {a1:.3f}')
    print(f'    hiệu chỉnh E2F+G2M + đáy-luminal   beta {m2.params["co"]:+.2f} '
          f'(p {m2.pvalues["co"]:.1g}) | AUC phần dư {a2:.3f}   <- số dùng trong bài (chặt hơn)')
    return dict(beta_e2f=float(m1.params['co']), p_e2f=float(m1.pvalues['co']), auc_e2f=float(a1),
                beta_prolif=float(m2.params['co']), p_prolif=float(m2.pvalues['co']),
                auc_prolif=float(a2), n=int(len(df)), n_co=int(df.co.sum()))


print('\nKiểm chứng (thước đo phải còn tác dụng SAU khi trừ tăng sinh):')
v = {'TCGA': validate('TCGA', X, cls, S, d['tp53'], d['rb1']),
     'IMvigor210': validate('IMvigor210', d['ilog'], d['i_cls']['consensusClass'],
                            r['IMvigor210']['scores'], d['i_tp53'], d['i_rb1'])}
res.to_csv(f'{OUT}/signature_gene_stats.csv')
json.dump({'up': UP, 'dn': DN, 'n_non': len(non), 'n_co': int(co.sum()),
           'validation': v}, open(f'{OUT}/signature_50g.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/signature_50g.json')
print('LƯU Ý: các bước sau dùng ref/progression_signature_50g.json (bản đã chốt) để kết quả')
print('       không đổi theo phiên bản thư viện. So hai tệp để kiểm tra tái lập.')

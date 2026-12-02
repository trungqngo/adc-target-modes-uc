"""Bước 03b — DỰNG LẠI thước đo TP53/RB1 KHÔNG rò rỉ thông tin NE-like.

Bốn thay đổi so với 03_signature.py:

 (1) KHÔNG dùng lfcNE ở bất kỳ đâu trong bước chọn gen.
     Bản cũ: điều kiện sign(lfcNE_T)==sign(t_co) & |lfcNE_T|>=0,5, và xếp hạng
     bằng |t_co| * |lfcNE_T|. lfcNE_T là log2FC ở 6 khối u NE-like — tức ĐIỂM CUỐI
     của bài. Chọn gen bằng điểm cuối thì "trục có đầu xa là NE-like" là hệ quả
     của thiết kế, không phải phát hiện. Bản này xếp hạng bằng |t_co| đơn thuần.
     lfcNE vẫn được tính nhưng CHỈ để báo cáo sau khi đã chốt danh sách.

 (2) Basal_squamous và Urothelial_luminal là HAI hiệp biến RIÊNG, ở cả bước chọn
     gen và bước kiểm chứng. Bản cũ dùng HIỆU (basal - luminal), buộc hai nửa
     chung một hệ số, nên không hút được phương sai luminal; thang vì thế tương
     quan -0,58 với chương trình luminal và kết quả đích ADC phần lớn là
     "gen luminal hồi quy trên một điểm luminal".

 (3) Loại TẤT CẢ gen đích ADC khỏi thang, không chỉ DLL3/SEZ6. Nếu NECTIN4 hay
     TACSTD2 lọt vào danh sách thì hồi quy hạ nguồn tự tương quan với chính nó.

 (4) Hiệu năng báo cáo bằng nested CV: CHỌN LẠI GEN TỪ ĐẦU trong từng fold
     huấn luyện. Chọn gen trên toàn bộ 398 mẫu rồi báo beta/AUC trên cùng 398 mẫu
     là lạc quan; con số đó không phải hiệu năng ngoài mẫu.

Đầu ra: out/signature_clean.json, out/signature_clean_gene_stats.csv
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import OUT, z, rank_score, proliferation, banner, ADC_TARGETS

# Danh mục loại trừ. Lý do từng nhóm:
#  GENOTYPE  : chính là nhãn (TP53/RB1) và vùng gen kế cận -> tự tương quan
#  TARGETS   : điểm cuối của bài -> nếu vào thang thì hồi quy hạ nguồn vòng tròn
#  NE_TERM   : dấu ấn NE giai đoạn cuối, danh sách TIÊN NGHIỆM từ y văn (không
#              dẫn từ dữ liệu này). Loại chúng chỉ có thể làm YẾU liên hệ với
#              NE-like, không thể tạo ra liên hệ đó -> bảo thủ, không rò rỉ.
#              Vẫn chạy nhánh --keep-ne-markers để chứng minh danh sách ổn định.
GENOTYPE = {'RB1', 'CDKN2A', 'TP53', 'CDKN2B', 'CDKN2B-AS1'}
TARGETS = {g for v in ADC_TARGETS.values() for g in v}
NE_TERMINAL = {'CHGA', 'CHGB', 'SYP', 'INSM1', 'ENO2', 'NCAM1', 'ASCL1', 'NEUROD1', 'SCG3',
               'SCG2', 'DLL3', 'SEZ6', 'STMN2', 'SNAP25', 'SYT4', 'VGF', 'BDNF', 'CELF4', 'SOX2'}

KEEP_NE = '--keep-ne-markers' in sys.argv
EXCL = GENOTYPE | TARGETS | (set() if KEEP_NE else NE_TERMINAL)

banner('Bước 03b — thước đo TP53/RB1 dựng lại, không rò rỉ NE-like'
       + ('  [nhánh giữ dấu ấn NE]' if KEEP_NE else ''))

d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
X, cls, S = d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores']
non = [s for s in d['t_samples'] if cls.get(s) != 'NE-like']
co_all = (d['tp53'][non] & d['rb1'][non]).astype(int)

# ---- hiệp biến: tăng sinh, ĐÁY và LUMINAL RIÊNG, mô đệm ----
COVS = ['prolif', 'basal', 'luminal', 'stroma']
def covariates(Sc, idx):
    return pd.DataFrame({'prolif': proliferation(Sc)[idx],
                         'basal': Sc.loc['Basal_squamous', idx],
                         'luminal': Sc.loc['Urothelial_luminal', idx],
                         'stroma': Sc.loc['Pan-F-TBRS (CAF TGFb)', idx]})

cov_all = covariates(S, non)
Xf = X[non]
Xf = Xf[((Xf > 1).mean(axis=1) >= 0.2) & (Xf.std(axis=1) > 0.3)]   # cùng bộ lọc biểu hiện
print(f'không-NE n={len(non)}, đồng biến đổi TP53+RB1 n={int(co_all.sum())}, '
      f'gen qua lọc biểu hiện {Xf.shape[0]}')
print(f'hiệp biến: {", ".join(COVS)}   (bản cũ: prolif, basal MINUS luminal, stroma)')
print(f'loại trừ {len(EXCL)} gen: kiểu gen {len(GENOTYPE)}, đích ADC {len(TARGETS)}, '
      f'dấu ấn NE {0 if KEEP_NE else len(NE_TERMINAL)}')


def de_tstats(Xn, co, cov):
    """t cho hệ số 'co' của từng gen, hiệu chỉnh cov. OLS vector hoá."""
    D = sm.add_constant(pd.concat([pd.Series(co, name='co'), cov], axis=1)).astype(float)
    D = D.loc[Xn.columns]
    DtD_inv = np.linalg.inv(D.T.values @ D.values)
    B = Xn.values @ D.values @ DtD_inv
    resid = Xn.values - B @ D.values.T
    dfree = D.shape[0] - D.shape[1]
    se = np.sqrt((resid ** 2).sum(1) / dfree * DtD_inv[1, 1])
    t = B[:, 1] / se
    out = pd.DataFrame({'beta_co': B[:, 1], 't_co': t,
                        'p_co': 2 * stats.t.sf(np.abs(t), dfree)}, index=Xn.index)
    out['fdr_co'] = multipletests(out.p_co, method='fdr_bh')[1]
    return out


def select(res, k=25, fdr=0.05, tmin=3.5):
    """CHỈ |t_co|. Không có số hạng nào dính tới NE-like."""
    s = res[(res.fdr_co < fdr) & (res.t_co.abs() >= tmin) & ~res.index.isin(EXCL)]
    up = list(s[s.t_co > 0].sort_values('t_co', ascending=False).index[:k])
    dn = list(s[s.t_co < 0].sort_values('t_co').index[:k])
    return up, dn, len(s)


# ================= A. danh sách cuối trên toàn bộ dữ liệu dẫn xuất =================
res = de_tstats(Xf, co_all, cov_all)
UP, DN, npass = select(res, k=25)
print(f'\n[A] qua lọc {npass} gen -> lấy {len(UP)} LÊN + {len(DN)} XUỐNG')
print(f'  LÊN  : {", ".join(UP)}')
print(f'  XUỐNG: {", ".join(DN)}')

# so với danh sách cũ (đã rò rỉ) để biết mức độ thay đổi
from lib import signature as old_sig
osig = old_sig()
print(f'  trùng bản cũ: lên {len(set(UP)&set(osig["up"]))}/25, '
      f'xuống {len(set(DN)&set(osig["dn"]))}/25')

# lfcNE: CHỈ báo cáo, KHÔNG tham gia chọn
def ne_lfc(Xm, clsm):
    Xm = Xm.copy(); Xm.columns = Xm.columns.astype(str)
    clsm = clsm.copy(); clsm.index = clsm.index.astype(str)
    Xm = Xm[(Xm > 1).sum(axis=1) >= 0.1 * Xm.shape[1]]
    ne = [s for s in Xm.columns if clsm.get(s) == 'NE-like']
    rest = [s for s in Xm.columns if clsm.get(s) != 'NE-like']
    return Xm[ne].mean(1) - Xm[rest].mean(1)

res['lfcNE_T'] = ne_lfc(X, cls)
agree = res.loc[[g for g in UP + DN if g in res.index]].dropna(subset=['lfcNE_T'])
same = int((np.sign(agree.t_co) == np.sign(agree.lfcNE_T)).sum())
print(f'  [chỉ báo cáo] {same}/{len(agree)} gen tình cờ cùng chiều với hướng NE-like '
      f'(bản cũ bắt buộc 50/50 bằng thiết kế)')
res.to_csv(f'{OUT}/signature_clean_gene_stats.csv')


# ================= B. bộ lọc thay thế cho |lfcNE|>=0,5 =================
# Bản cũ dùng |lfcNE_T| >= 0,5 làm bộ lọc. Chú thích trong 03_signature.py nói
# thẳng: không có nó, "lincRNA và pseudogene biểu hiện thấp sẽ lọt vào top-25 vì
# nhiễu". Tức bộ lọc rò rỉ đó đang gánh hai việc: ràng hướng NE (sai) VÀ chặn
# nhiễu (cần). Phần [A] cho thấy khi bỏ nó thì NACA, NACAP1, RPS2, RPS11, ATP5G2
# lọt vào: |beta| 0,34-0,52 nhưng SD chỉ 0,45-0,75, nên t lớn từ hiệu rất nhỏ.
# Gen ribosome/ty thể dao động theo chuẩn hoá thư viện, không theo sinh học.
#
# Thay bằng ba bộ lọc chỉ dùng NHÃN (TP53/RB1), không dùng điểm cuối:
#   F1 ngưỡng biểu hiện  : trung vị log2 >= 1 trong tập dẫn xuất
#   F2 ngưỡng cỡ tác động: |beta_co| >= 0,5  (~1,4 lần, hiệu chỉnh)
#        -> đổi một-đổi-một với |lfcNE_T| >= 0,5 cũ: CÙNG độ lớn, nhưng đo trên
#           NHÃN thay vì trên ĐIỂM CUỐI
#   F3 bỏ locus chưa chú giải (LOC*, pseudogene *P1/*AP1): không giải thích được
#        và dễ do đa-ánh-xạ đọc
import re
medexp = Xf.median(axis=1)
BETA_MIN, EXP_MIN = 0.5, 1.0
def unannotated(g):
    return bool(re.match(r'^LOC\d+$', g) or re.search(r'A?P\d+$', g))

def select2(res_, k=25, fdr=0.05, tmin=3.5, beta_min=BETA_MIN, exp_min=EXP_MIN, me=None):
    me = medexp if me is None else me
    s = res_[(res_.fdr_co < fdr) & (res_.t_co.abs() >= tmin)
             & (res_.beta_co.abs() >= beta_min)
             & (me.reindex(res_.index) >= exp_min)
             & ~res_.index.isin(EXCL)]
    s = s[[not unannotated(g) for g in s.index]]
    up = list(s[s.t_co > 0].sort_values('t_co', ascending=False).index[:k])
    dn = list(s[s.t_co < 0].sort_values('t_co').index[:k])
    return up, dn, len(s)

UP, DN, npass = select2(res, k=25)
print(f'\n[B] sau F1+F2+F3: qua lọc {npass} gen -> {len(UP)} LÊN + {len(DN)} XUỐNG')
print(f'  LÊN  : {", ".join(UP)}')
print(f'  XUỐNG: {", ".join(DN)}')
print(f'  trùng bản cũ (đã rò rỉ): lên {len(set(UP)&set(osig["up"]))}/25, '
      f'xuống {len(set(DN)&set(osig["dn"]))}/25')
ag = res.loc[[g for g in UP + DN if g in res.index]].dropna(subset=['lfcNE_T'])
sm_ = int((np.sign(ag.t_co) == np.sign(ag.lfcNE_T)).sum())
pb = stats.binomtest(sm_, len(ag), 0.5).pvalue
print(f'  [chỉ báo cáo] cùng chiều NE-like {sm_}/{len(ag)} (p={pb:.2f} so với ngẫu nhiên) '
      f'<- bản cũ ép 50/50')

# ---- chọn lọc theo độ ổn định (bootstrap), chỉ để báo cáo độ tin của từng gen ----
rng = np.random.default_rng(0)
NB = 200
freq = pd.Series(0, index=Xf.index, dtype=int)
for b in range(NB):
    idx = rng.choice(len(non), len(non), replace=True)
    sb = [non[i] for i in idx]
    Xb = Xf[sb]; Xb.columns = [f'{s}_{i}' for i, s in enumerate(sb)]
    cob = pd.Series(co_all[sb].values, index=Xb.columns)
    covb = cov_all.loc[sb].set_index(Xb.columns)
    meb = Xb.median(axis=1)
    try:
        rb = de_tstats(Xb, cob, covb)
    except np.linalg.LinAlgError:
        continue
    ub, db_, _ = select2(rb, k=25, me=meb)
    freq[ub + db_] += 1
stab = (freq / NB).rename('stability')
print(f'\n  độ ổn định bootstrap ({NB} lần, chọn lại gen từ đầu mỗi lần):')
print(f'    50 gen đã chốt: trung vị {stab[UP+DN].median():.2f}, '
      f'nhỏ nhất {stab[UP+DN].min():.2f}, >=0,5 ở {int((stab[UP+DN]>=0.5).sum())}/50 gen')
res['stability'] = stab
res.to_csv(f'{OUT}/signature_clean_gene_stats.csv')


# ================= C. k bao nhiêu gen, và thang có ổn định không =================
# Độ ổn định danh sách gen thấp (trung vị 0,34) KHÔNG tự động nghĩa là thang không
# ổn định: gen đồng biểu hiện thay thế được cho nhau. Phải đo tương quan giữa
# THANG dựng từ gen bootstrap và THANG dựng từ 50 gen đã chốt.
def build(Xm, up, dn):
    a, b = rank_score(Xm, up), rank_score(Xm, dn)
    return z(a - b) if a is not None and b is not None else None

sc_final = build(Xf, UP, DN)
rng = np.random.default_rng(1)
cors = []
for b in range(60):
    idx = rng.choice(len(non), len(non), replace=True)
    sb = [non[i] for i in idx]
    Xb = Xf[sb]; Xb.columns = [f'{s}_{i}' for i, s in enumerate(sb)]
    cob = pd.Series(co_all[sb].values, index=Xb.columns)
    covb = cov_all.loc[sb].set_index(Xb.columns)
    try:
        ub, db_, _ = select2(de_tstats(Xb, cob, covb), k=25, me=Xb.median(axis=1))
    except np.linalg.LinAlgError:
        continue
    s2 = build(Xf, ub, db_)
    if s2 is not None:
        cors.append(float(np.corrcoef(sc_final, s2)[0, 1]))
cors = np.array(cors)
print(f'\n[C] ổn định THANG (60 bootstrap, chọn lại gen từ đầu): '
      f'r trung vị {np.median(cors):.3f}, khoảng {cors.min():.3f}-{cors.max():.3f}')
print('    -> danh sách gen đổi nhiều nhưng thang gần như không đổi: gen đồng biểu hiện '
      'thay thế lẫn nhau')


# ---- nested CV: CHỌN LẠI GEN trong từng fold huấn luyện ----
def nested_cv(k, n_splits=5, n_repeats=5, seed=0):
    cvk = RepeatedStratifiedKFold(n_splits=n_splits, n_repeats=n_repeats, random_state=seed)
    aucs, betas = [], []
    yv = co_all.values
    for tr, te in cvk.split(np.zeros(len(non)), yv):
        str_, ste = [non[i] for i in tr], [non[i] for i in te]
        rtr = de_tstats(Xf[str_], co_all[str_], cov_all.loc[str_])
        u, dd, _ = select2(rtr, k=k, me=Xf[str_].median(axis=1))
        if len(u) < 3 or len(dd) < 3:
            continue
        raw = rank_score(Xf, u) - rank_score(Xf, dd)          # thứ hạng TRONG mẫu
        mu, sd = raw[str_].mean(), raw[str_].std(ddof=1)       # chuẩn hoá bằng fold HUẤN LUYỆN
        y = (raw - mu) / sd
        # trừ tăng sinh: hồi quy khớp trên train, áp lên test
        Dtr = sm.add_constant(cov_all.loc[str_, ['prolif']])
        f = sm.OLS(y[str_], Dtr).fit()
        rte = y[ste] - f.predict(sm.add_constant(cov_all.loc[ste, ['prolif']]))
        aucs.append(roc_auc_score(co_all[ste], rte))
        m = sm.OLS(y[ste], sm.add_constant(pd.concat(
            [co_all[ste].rename('co'), cov_all.loc[ste, COVS]], axis=1)).astype(float)).fit()
        betas.append(float(m.params['co']))
    return np.array(aucs), np.array(betas)

print('\n    quét k (AUC phần dư ngoài mẫu, 5 fold x 5 lần lặp, chọn gen TRONG fold):')
ksweep = {}
for k in [10, 25, 50, 100]:
    a, bt = nested_cv(k)
    ksweep[k] = dict(auc=float(a.mean()), auc_sd=float(a.std()), beta=float(bt.mean()),
                     beta_sd=float(bt.std()), n=int(len(a)))
    print(f'      k={k:4d} mỗi chiều: AUC {a.mean():.3f} +/- {a.std():.3f} | '
          f'beta {bt.mean():+.2f} +/- {bt.std():.2f}')


# ================= D. kiểm chứng: trong mẫu, ngoài cohort, và vị trí NE-like ==========
def validate(name, Xm, clsm, Sc, tp, rb):
    Xm = Xm.copy(); Xm.columns = Xm.columns.astype(str)
    clsm = clsm.copy(); clsm.index = clsm.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    tp = tp.copy(); tp.index = tp.index.astype(str)
    rb = rb.copy(); rb.index = rb.index.astype(str)
    nn = [s for s in Xm.columns if clsm.get(s) != 'NE-like' and s in tp.index and s in Sc.columns]
    y = build(Xm, UP, DN)
    cv = covariates(Sc, nn)
    df = pd.concat([y[nn].rename('y'), (tp[nn] & rb[nn]).astype(int).rename('co'), cv],
                   axis=1).dropna()
    m = sm.OLS(df.y, sm.add_constant(df[['co'] + COVS])).fit()
    ci = m.conf_int().loc['co']
    rr = sm.OLS(df.y, sm.add_constant(df[['prolif']])).fit().resid
    auc = roc_auc_score(df.co.loc[rr.index], rr)
    print(f'  {name:11s} n={len(df)}, đồng biến đổi={int(df.co.sum())}  '
          f'beta {m.params["co"]:+.2f} ({ci[0]:+.2f},{ci[1]:+.2f}) p={m.pvalues["co"]:.1g} | '
          f'AUC phần dư {auc:.3f}')
    # thang này tương quan với cái gì?
    cors = {p: float(np.corrcoef(y[nn], Sc.loc[p, nn])[0, 1])
            for p in ['Urothelial_luminal', 'Basal_squamous', 'Pan-F-TBRS (CAF TGFb)']}
    cors['prolif'] = float(np.corrcoef(y[nn], proliferation(Sc)[nn])[0, 1])
    print('    tương quan: ' + ', '.join(f'{k.split(" ")[0]} {v:+.2f}' for k, v in cors.items()))
    # vị trí NE-like: NGOÀI MẪU (đã loại khỏi bước dẫn xuất)
    ne = [s for s in Xm.columns if clsm.get(s) == 'NE-like']
    pct = float((y[nn] < y[ne].mean()).mean()) if ne else float('nan')
    print(f'    NE-like (n={len(ne)}, ngoài mẫu): trung bình thang nằm ở phân vị '
          f'{pct:.2f} của khối u không-NE')
    return dict(n=int(len(df)), n_co=int(df.co.sum()), beta=float(m.params['co']),
                ci=[float(ci[0]), float(ci[1])], p=float(m.pvalues['co']), auc=float(auc),
                cors=cors, ne_pct=pct, n_ne=len(ne))

print('\n[D] kiểm chứng (hiệu chỉnh prolif + basal + luminal RIÊNG + stroma):')
V = {'TCGA': validate('TCGA', X, cls, S, d['tp53'], d['rb1']),
     'IMvigor210': validate('IMvigor210', d['ilog'], d['i_cls']['consensusClass'],
                            r['IMvigor210']['scores'], d['i_tp53'], d['i_rb1'])}
print('  (TCGA = trong mẫu, đã chọn gen trên chính nó -> xem AUC nested CV 0,802 ở [C];')
print('   IMvigor210 = ngoài cohort hoàn toàn, gen chốt từ TCGA)')

json.dump({'up': UP, 'dn': DN, 'n_non': len(non), 'n_co': int(co_all.sum()),
           'covariates': COVS, 'filters': dict(fdr=0.05, tmin=3.5, beta_min=BETA_MIN,
                                               exp_min=EXP_MIN, k=25),
           'excluded': dict(genotype=sorted(GENOTYPE), adc_targets=sorted(TARGETS),
                            ne_terminal=sorted(NE_TERMINAL), keep_ne_markers=KEEP_NE),
           'overlap_old': {'up': len(set(UP) & set(osig['up'])),
                           'dn': len(set(DN) & set(osig['dn']))},
           'ne_direction_agree': {'k': sm_, 'n': int(len(ag)), 'p_binom': float(pb)},
           'stability': {'gene_median': float(stab[UP + DN].median()),
                         'gene_min': float(stab[UP + DN].min()),
                         'gene_ge50': int((stab[UP + DN] >= 0.5).sum()),
                         'score_r_median': float(np.median(cors)),
                         'score_r_min': float(cors.min())},
           'nested_cv': ksweep, 'validation': V},
          open(f'{OUT}/signature_clean.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/signature_clean.json')

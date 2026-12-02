"""Bước 33 — UROMOL (NMIBC, n=371): cohort thứ ba, giai đoạn chưa xâm lấn cơ.

Vai trò trong bài: KHÔNG phải để kiểm null kiểu gen (chỉ 12 ca đồng biến đổi,
không đủ lực), mà để kiểm hai điều có đủ lực ở n=371:
  (1) biệt hoá luminal có phải yếu tố áp đảo của NECTIN-4/TROP-2 ở NMIBC nữa không
  (2) ở giai đoạn chưa xâm lấn cơ, nơi chuyển dạng NE gần như không xảy ra,
      đích có biến thiên theo trục kiểu gen không
Dữ liệu: ma trận biểu hiện thang tuyệt đối (log), đột biến từ Annotated_somatic_variants.
"""
import os, sys, json, numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.stats.power import TTestIndPower
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import OUT, REF, z, rank_score, gene_z, first_present, genesets, signature, banner

UD = '/home/claude/uromol-data/csv'
EPI = ['EPCAM', 'KRT7', 'KRT8', 'KRT18', 'KRT19', 'CDH1']
TAR = {'NECTIN-4': ['NECTIN4', 'PVRL4'], 'TROP-2': ['TACSTD2'], 'DLL3': ['DLL3'], 'SEZ6': ['SEZ6']}
NE_PURE = ['CHGA', 'CHGB', 'SYP', 'INSM1', 'ASCL1', 'SOX2']      # khong co NCAM1/SEZ6/DLL3

banner('Bước 33 — UROMOL, ung thư bàng quang chưa xâm lấn cơ')
X = pd.read_csv(f'{UD}/Gene_expression_matrix.csv.gz', index_col=0)
X = X[~X.index.duplicated()]
print(f'{X.shape[0]} gen x {X.shape[1]} mẫu (thang tuyệt đối, min {X.values.min():.1f} '
      f'max {X.values.max():.1f})')
cl = pd.read_csv(f'{UD}/Clinical_and_molecular_features.csv', low_memory=False)
cl = cl[cl.UROMOL_ID.isin(X.columns)].set_index('UROMOL_ID')
v = pd.read_csv(f'{UD}/Annotated_somatic_variants.csv.gz', low_memory=False)
SIL = ['Silent', "3'UTR", "5'UTR", 'Intron', "3'Flank", "5'Flank", 'RNA', 'IGR']
v = v[~v.Variant_Classification.isin(SIL)]
tp = pd.Series({s: int(s in set(v.loc[v.Hugo_Symbol == 'TP53', 'UROMOL_ID'])) for s in X.columns})
rb = pd.Series({s: int(s in set(v.loc[v.Hugo_Symbol == 'RB1', 'UROMOL_ID'])) for s in X.columns})
co = (tp & rb).astype(int)
print(f'  TP53 {int(tp.sum())}, RB1 {int(rb.sum())}, đồng biến đổi {int(co.sum())}  '
      f'(chỉ ĐỘT BIẾN, không có số bản sao)')
print(f'  giai đoạn: {cl.Tumor_stage.value_counts().to_dict()}')

gs = genesets()
S = pd.DataFrame({k: rank_score(X, g) for k, g in gs.items()
                  if rank_score(X, g) is not None}).T
prolif = z(z(S.loc['HALLMARK_E2F_TARGETS']) + z(S.loc['HALLMARK_G2M_CHECKPOINT']))
sig = signature()
G = z(rank_score(X, sig['up']) - rank_score(X, sig['dn']))
nesc = z(rank_score(X, NE_PURE))
print(f'  điểm NE: trung bình {nesc.mean():+.2f}, cao nhất {nesc.max():+.2f}, '
      f'số mẫu > 2 SD: {int((nesc > 2).sum())}  -> chuyển dạng NE gần như không có')
cov = pd.DataFrame({'prolif': prolif, 'basal': S.loc['Basal_squamous'],
                    'luminal': S.loc['Urothelial_luminal'],
                    'stroma': S.loc['Pan-F-TBRS (CAF TGFb)'], 'epi': rank_score(X, EPI)})

R = {'n': int(X.shape[1]), 'n_co': int(co.sum())}
n1 = int(co.sum()); n0 = X.shape[1] - n1
mde = TTestIndPower().solve_power(effect_size=None, nobs1=n1, alpha=0.05, power=0.8, ratio=n0/n1)
print(f'\n  cỡ tác động nhỏ nhất phát hiện được cho kiểu gen (80% lực): {mde:.2f} SD '
      f'-> KHÔNG đủ lực, chỉ báo cáo khoảng tin cậy')

print(f'\n{"đích":10s} {"luminal -> đích":>22s} {"trục G -> đích":>22s} {"kiểu gen -> đích":>22s}')
for t, al in TAR.items():
    g = first_present(X, al)
    if g is None:
        print(f'{t:10s} không có trong cohort'); continue
    y = gene_z(X, g)
    # (1) luminal, hieu chinh phan con lai
    d1 = pd.concat([y.rename('y'), cov], axis=1).dropna()
    m1 = sm.OLS(d1.y, sm.add_constant(d1.drop(columns='y'))).fit()
    c1 = m1.conf_int().loc['luminal']
    # (2) truc G, hieu chinh day du gom luminal rieng
    d2 = pd.concat([y.rename('y'), G.rename('x'), cov], axis=1).dropna()
    m2 = sm.OLS(d2.y, sm.add_constant(d2.drop(columns='y'))).fit()
    c2 = m2.conf_int().loc['x']
    # (3) kieu gen
    d3 = pd.concat([y.rename('y'), co.rename('co'), cov], axis=1).dropna()
    m3 = sm.OLS(d3.y, sm.add_constant(d3.drop(columns='y'))).fit()
    c3 = m3.conf_int().loc['co']
    print(f'{t:10s} {m1.params["luminal"]:+.2f} ({c1[0]:+.2f},{c1[1]:+.2f}) p={m1.pvalues["luminal"]:<7.1g}'
          f' {m2.params["x"]:+.3f} ({c2[0]:+.3f},{c2[1]:+.3f}) p={m2.pvalues["x"]:<6.1g}'
          f' {m3.params["co"]:+.2f} ({c3[0]:+.2f},{c3[1]:+.2f}) p={m3.pvalues["co"]:.1g}')
    R[t] = dict(b_luminal=float(m1.params['luminal']), lum_lo=float(c1[0]), lum_hi=float(c1[1]),
                p_luminal=float(m1.pvalues['luminal']),
                bG=float(m2.params['x']), G_lo=float(c2[0]), G_hi=float(c2[1]),
                pG=float(m2.pvalues['x']),
                b_geno=float(m3.params['co']), geno_lo=float(c3[0]), geno_hi=float(c3[1]),
                p_geno=float(m3.pvalues['co']))

# kieu gen -> luminal (duong a), o NMIBC
da = pd.concat([cov.luminal.rename('y'), co.rename('co'),
                cov[['prolif', 'basal', 'stroma']]], axis=1).dropna()
ma = sm.OLS(da.y, sm.add_constant(da.drop(columns='y'))).fit()
ca = ma.conf_int().loc['co']
print(f'\n  [đường a] kiểu gen -> luminal: {ma.params["co"]:+.3f} '
      f'({ca[0]:+.3f},{ca[1]:+.3f}) p={ma.pvalues["co"]:.1g}')
R['path_a'] = dict(b=float(ma.params['co']), lo=float(ca[0]), hi=float(ca[1]),
                   p=float(ma.pvalues['co']))
R['mde_genotype'] = float(mde)
R['ne_max'] = float(nesc.max())
json.dump(R, open(f'{OUT}/uromol_clean.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/uromol_clean.json')

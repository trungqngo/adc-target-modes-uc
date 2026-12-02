"""Bước 18 — bản đồ toàn bộ đích ADC theo trục chuyển dạng.

Panel gồm đích của ADC đã được phê duyệt hoặc đang thử nghiệm ở ung thư biểu mô
niệu và ở ung thư thần kinh nội tiết, cộng vài đích tham chiếu không phải ADC.
Đây là một PHÉP SÀNG: panel lớn nên mọi p đều hiệu chỉnh Benjamini-Hochberg, và
không phát biểu nào được đưa ra nếu không lặp lại ở CẢ HAI cohort.

Trục B (tâm NE-like đồng thuận) là trục chính vì bước 15 cho thấy nó mang mức
giảm của đích; trục A (thang 50 gen) báo cáo kèm. MỌI gen trong panel đều bị loại
khỏi tâm trước khi tính trục B, nếu không gen đích tự định nghĩa trục đo nó.
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, REF, CAF, z, rank_score, gene_z, first_present,
                 progression_score, proliferation, basal_luminal, quintiles, banner)

# đích : (gen, thuốc/bối cảnh)
PANEL = {
    'NECTIN-4':   (['NECTIN4', 'PVRL4'], 'enfortumab vedotin — UC, đã phê duyệt'),
    'TROP-2':     (['TACSTD2'], 'sacituzumab govitecan, datopotamab — UC/phổi'),
    'HER2':       (['ERBB2'], 'disitamab vedotin, T-DXd — UC, đã phê duyệt'),
    'HER3':       (['ERBB3'], 'patritumab deruxtecan'),
    'EGFR':       (['EGFR'], 'nhiều ADC'),
    'cMET':       (['MET'], 'telisotuzumab vedotin'),
    'ITGB6':      (['ITGB6'], 'SGN-B6A — thử nghiệm ở UC'),
    'LIV-1':      (['SLC39A6'], 'ladiratuzumab vedotin — thử nghiệm ở UC'),
    'SLITRK6':    (['SLITRK6'], 'sirtratumab vedotin — thử nghiệm ở UC'),
    'TF':         (['F3'], 'tisotumab vedotin'),
    'EPCAM':      (['EPCAM'], 'nhiều ADC'),
    'MUC1':       (['MUC1'], 'nhiều ADC'),
    'MUC16':      (['MUC16'], 'oportuzumab/nhiều ADC'),
    'CEACAM5':    (['CEACAM5'], 'tusamitamab ravtansine'),
    'FOLR1':      (['FOLR1'], 'mirvetuximab'),
    'NaPi2b':     (['SLC34A2'], 'lifastuzumab vedotin'),
    'CDH6':       (['CDH6'], 'raludotatug deruxtecan'),
    'CDH17':      (['CDH17'], 'ADC tiền lâm sàng'),
    'CLDN6':      (['CLDN6'], 'ADC/CAR'),
    'CLDN18':     (['CLDN18'], 'zolbetuximab'),
    'CA9':        (['CA9'], 'girentuximab'),
    'AXL':        (['AXL'], 'enapotamab vedotin'),
    'ROR1':       (['ROR1'], 'zilovertamab vedotin'),
    'ROR2':       (['ROR2'], 'ozuriftamab vedotin'),
    'PTK7':       (['PTK7'], 'cofetuzumab pelidotin'),
    '5T4':        (['TPBG'], 'ADC 5T4'),
    'LY6E':       (['LY6E'], 'ADC LY6E'),
    'ENPP3':      (['ENPP3'], 'AGS-16C3F'),
    'TIM-1':      (['HAVCR1'], 'CDX-014'),
    'CD46':       (['CD46'], 'FOR46'),
    'MSLN':       (['MSLN'], 'anetumab ravtansine'),
    'GPC3':       (['GPC3'], 'ADC GPC3'),
    'GPC2':       (['GPC2'], 'ADC GPC2 — u thần kinh'),
    'PSMA':       (['FOLH1'], 'ADC/phóng xạ phối tử'),
    'STEAP1':     (['STEAP1'], 'xaluritamig'),
    'STEAP2':     (['STEAP2'], 'tiền lâm sàng'),
    'TMEFF2':     (['TMEFF2'], 'ADC tiền lâm sàng'),
    'DLL3':       (['DLL3'], 'tarlatamab — NE, đã phê duyệt'),
    'SEZ6':       (['SEZ6'], 'ABBV-706 — NE'),
    'B7-H3':      (['CD276'], 'ifinatamab deruxtecan — NE'),
    'CD56':       (['NCAM1'], 'lorvotuzumab mertansine — NE'),
    'SSTR2':      (['SSTR2'], 'phóng xạ phối tử — NET'),
    'GRPR':       (['GRPR'], '177Lu-NeoB'),
    'DCLK1':      (['DCLK1'], 'ADC tiền lâm sàng'),
    'CDON':       (['CDON'], 'tham chiếu'),
    'FGFR3':      (['FGFR3'], 'erdafitinib — không phải ADC, tham chiếu UC'),
}
ALL_GENES = sorted({g for v, _ in PANEL.values() for g in v})


def ne_centroid_cor(logx):
    cent = pd.read_csv(f'{REF}/centroids_consensusMIBC.csv')
    cent['hgnc_symbol'] = cent['hgnc_symbol'].astype(str)
    inside = sorted(set(cent.hgnc_symbol) & set(ALL_GENES))
    cent = cent[~cent.hgnc_symbol.isin(ALL_GENES)]
    keep = [g for g in cent.hgnc_symbol if g in logx.index]
    c = cent.drop_duplicates('hgnc_symbol').set_index('hgnc_symbol').loc[keep, 'NE-like']
    x = logx.loc[keep]
    r = {}
    for s in x.columns:
        v = x[s].values.astype(float)
        ok = ~np.isnan(v)
        r[s] = np.corrcoef(v[ok], c.values[ok])[0, 1]
    return pd.Series(r), inside, len(keep)


banner('Bước 18 — bản đồ đích ADC')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
rows = []

for name, X, cl, Sc in [('TCGA', d['tlog_sym'], d['t_cls'], r['TCGA']['scores']),
                        ('IMvigor210', d['ilog'], d['i_cls'], r['IMvigor210']['scores'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cl = cl.copy(); cl.index = cl.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    non = [s for s in X.columns if cl['consensusClass'].get(s) != 'NE-like']
    ne = [s for s in X.columns if cl['consensusClass'].get(s) == 'NE-like']
    A = z(progression_score(X))[non]
    Braw, inside, nkeep = ne_centroid_cor(X)
    B = z(Braw)[non]
    prolif, bl, caf = proliferation(Sc)[non], basal_luminal(Sc)[non], rank_score(X, CAF)[non]
    q = quintiles(A)
    print(f'\n{name}: không-NE n={len(non)}, NE-like n={len(ne)}; '
          f'trục B dùng {nkeep} gen của tâm')
    if name == 'TCGA':
        print(f'  gen panel nằm trong tâm, đã loại khỏi trục B: {inside}')
    miss = []
    for lab, (al, drug) in PANEL.items():
        g = first_present(X, al)
        if g is None:
            miss.append(lab); continue
        v = gene_z(X, g)
        df = pd.DataFrame({'y': v[non], 'A': A, 'B': B, 'prolif': prolif,
                           'bl': bl, 'caf': caf}).dropna()
        if df.y.std() == 0:
            miss.append(lab); continue
        ma = sm.OLS(df.y, sm.add_constant(df[['A', 'prolif', 'bl', 'caf']])).fit()
        mb = sm.OLS(df.y, sm.add_constant(df[['B', 'prolif', 'bl', 'caf']])).fit()
        la, ha = ma.conf_int().loc['A']; lb, hb = mb.conf_int().loc['B']
        rows.append(dict(cohort=name, target=lab, gene=g, drug=drug,
                         Q1=float(v[non][q == 'Q1'].mean()), Q5=float(v[non][q == 'Q5'].mean()),
                         NE_like=float(v[ne].mean()) if ne else np.nan,
                         bA=float(ma.params['A']), bA_lo=float(la), bA_hi=float(ha),
                         pA=float(ma.pvalues['A']),
                         bB=float(mb.params['B']), bB_lo=float(lb), bB_hi=float(hb),
                         pB=float(mb.pvalues['B'])))
    if miss:
        print(f'  không có gen trong cohort này: {miss}')

T = pd.DataFrame(rows)
for c, src in [('qA', 'pA'), ('qB', 'pB')]:
    T[c] = T.groupby('cohort')[src].transform(lambda x: multipletests(x, method='fdr_bh')[1])
T.to_csv(f'{OUT}/target_atlas.csv', index=False)

# ---- phân loại: chỉ nhận khi LẶP LẠI ở cả hai cohort (q<0,05 và cùng dấu) ----
P = T.pivot_table(index='target', columns='cohort',
                  values=['bB', 'qB', 'bA', 'qA', 'NE_like'])
both = [t for t in P.index if not P.loc[t].isna().any()]


def cls(t):
    b = [P.loc[t, ('bB', c)] for c in ['TCGA', 'IMvigor210']]
    qq = [P.loc[t, ('qB', c)] for c in ['TCGA', 'IMvigor210']]
    ok = all(x < 0.05 for x in qq)
    if ok and all(x < 0 for x in b): return 'mòn dọc trục'
    if ok and all(x > 0 for x in b): return 'tăng dọc trục'
    return 'phẳng dọc trục'


def endp(t):
    n = [P.loc[t, ('NE_like', c)] for c in ['TCGA', 'IMvigor210']]
    if all(x >= 1 for x in n): return 'CAO ở điểm cuối'
    if all(x <= -1 for x in n): return 'MẤT ở điểm cuối'
    return 'không đổi ở điểm cuối'


print('\n' + '=' * 78)
print('PHÂN LOẠI — chỉ tính đích lặp lại ở CẢ HAI cohort (FDR q<0,05, cùng dấu)')
print('=' * 78)
grp = {}
for t in both:
    grp.setdefault((cls(t), endp(t)), []).append(t)
order = ['mòn dọc trục', 'phẳng dọc trục', 'tăng dọc trục']
for c in order:
    for e in ['MẤT ở điểm cuối', 'không đổi ở điểm cuối', 'CAO ở điểm cuối']:
        if (c, e) in grp:
            ts = grp[(c, e)]
            print(f'\n[{c}  +  {e}]  n={len(ts)}')
            for t in sorted(ts, key=lambda x: P.loc[x, ('bB', 'TCGA')]):
                bt, bi = P.loc[t, ('bB', 'TCGA')], P.loc[t, ('bB', 'IMvigor210')]
                nt, ni = P.loc[t, ('NE_like', 'TCGA')], P.loc[t, ('NE_like', 'IMvigor210')]
                print(f'   {t:10s} bB {bt:+5.2f}/{bi:+5.2f}   NE {nt:+5.2f}/{ni:+5.2f}   '
                      f'{PANEL[t][1]}')
json.dump({'n_targets': len(both)}, open(f'{OUT}/target_atlas.json', 'w'))
print(f'\n-> {len(both)} đích có mặt ở cả hai cohort; đã lưu {OUT}/target_atlas.csv')

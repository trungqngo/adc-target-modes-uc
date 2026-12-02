"""Bước 32 — bảng 46 đích ADC, làm lại sạch.

Ba chỗ bản cũ (bước 18) sai:
 (1) hiệp biến là HIỆU basal-luminal -> không hút được phương sai luminal
 (2) nhãn NE-like dẫn từ centroid CÓ CHỨA 13 gen trong chính bảng đích
     (CEACAM5, ERBB2, F3, GPC3, ITGB6, LY6E, MUC16, NCAM1, NECTIN4, ROR2,
      SEZ6, SLITRK6, TACSTD2) -> so "NE-like vs còn lại" cho 13 đích đó là vòng tròn
 (3) thang dẫn xuất còn rò rỉ lfcNE

Bản này: một centroid DUY NHẤT đã bỏ cả 13 gen (844 dòng), dùng cho CẢ nhãn
NE-like VÀ trục kiểu hình; hiệp biến tách luminal riêng; thang là bản 03b.
"""
import os, sys, json, pickle, numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import OUT, REF, LEV, z, rank_score, gene_z, first_present, proliferation, signature, banner

EPI = ['EPCAM', 'KRT7', 'KRT8', 'KRT18', 'KRT19', 'CDH1']
PANEL = {
 'NECTIN-4': ['NECTIN4','PVRL4'], 'TROP-2': ['TACSTD2'], 'HER2': ['ERBB2'], 'HER3': ['ERBB3'],
 'EGFR': ['EGFR'], 'cMET': ['MET'], 'ITGB6': ['ITGB6'], 'LIV-1': ['SLC39A6'],
 'SLITRK6': ['SLITRK6'], 'TF': ['F3'], 'EPCAM': ['EPCAM'], 'MUC1': ['MUC1'], 'MUC16': ['MUC16'],
 'CEACAM5': ['CEACAM5'], 'FOLR1': ['FOLR1'], 'NaPi2b': ['SLC34A2'], 'CDH6': ['CDH6'],
 'CDH17': ['CDH17'], 'CLDN6': ['CLDN6'], 'CLDN18': ['CLDN18'], 'CA9': ['CA9'], 'AXL': ['AXL'],
 'ROR1': ['ROR1'], 'ROR2': ['ROR2'], 'PTK7': ['PTK7'], '5T4': ['TPBG'], 'LY6E': ['LY6E'],
 'ENPP3': ['ENPP3'], 'TIM-1': ['HAVCR1'], 'CD46': ['CD46'], 'MSLN': ['MSLN'], 'GPC3': ['GPC3'],
 'GPC2': ['GPC2'], 'PSMA': ['FOLH1'], 'STEAP1': ['STEAP1'], 'STEAP2': ['STEAP2'],
 'TMEFF2': ['TMEFF2'], 'DLL3': ['DLL3'], 'SEZ6': ['SEZ6'], 'B7-H3': ['CD276'],
 'CD56': ['NCAM1'], 'SSTR2': ['SSTR2'], 'GRPR': ['GRPR'], 'DCLK1': ['DCLK1'],
 'CDON': ['CDON'], 'FGFR3': ['FGFR3']}
ALLG = {g for v in PANEL.values() for g in v}

banner('Bước 32 — bảng 46 đích, centroid không chứa đích')
cent = pd.read_csv(f'{REF}/centroids_consensusMIBC.csv')
cent['entrezgene'] = cent['entrezgene'].astype(str)
dsym = sorted(ALLG & set(cent.hgnc_symbol.astype(str)))
dez = set(cent.loc[cent.hgnc_symbol.isin(dsym), 'entrezgene'])
print(f'bỏ {len(dsym)} gen khỏi centroid: {", ".join(dsym)}')
print(f'centroid {len(cent)} -> {len(cent)-len(dsym)} dòng, dùng cho CẢ nhãn và trục kiểu hình')
sig = signature()
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb')); r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))


def classify_and_axis(logx, key, drop):
    c = cent[~cent[key].astype(str).isin(drop)].drop_duplicates(key)
    keep = [g for g in c[key].astype(str) if g in logx.index]
    cc = c.set_index(key).loc[keep, LEV]
    out, pax = {}, {}
    for s in logx.columns:
        v = logx.loc[keep, s].values.astype(float); ok = ~np.isnan(v)
        cr = [np.corrcoef(v[ok], cc[l].values[ok])[0, 1] for l in LEV]
        out[s] = cr; pax[s] = cr[LEV.index('NE-like')]
    cd = pd.DataFrame(out, index=LEV).T
    lab = cd.idxmax(axis=1).where(cd.max(axis=1) >= 0.2)
    return lab, z(pd.Series(pax)), len(keep)


rows = []
for nm, Xm, Sc, logc, key, drop in [
        ('TCGA', d['tlog_sym'], r['TCGA']['scores'], d['t_entrez'], 'entrezgene', dez),
        ('IMvigor210', d['ilog'], r['IMvigor210']['scores'], d['ilog'], 'hgnc_symbol', set(dsym))]:
    Xm = Xm.copy(); Xm.columns = Xm.columns.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    lab, P, ng = classify_and_axis(logc, key, drop)
    lab.index = lab.index.astype(str); P.index = P.index.astype(str)
    nn = [s for s in Xm.columns if lab.get(s) != 'NE-like' and s in Sc.columns and s in P.index]
    ne = [s for s in Xm.columns if lab.get(s) == 'NE-like']
    G = z(rank_score(Xm, sig['up']) - rank_score(Xm, sig['dn']))
    cov = pd.DataFrame({'prolif': proliferation(Sc), 'basal': Sc.loc['Basal_squamous'],
                        'luminal': Sc.loc['Urothelial_luminal'],
                        'stroma': Sc.loc['Pan-F-TBRS (CAF TGFb)'], 'epi': rank_score(Xm, EPI)})
    print(f'\n{nm}: {ng} gen tâm, NE-like n={len(ne)}, không-NE n={len(nn)}, '
          f'r(G,P)={np.corrcoef(G[nn], P[nn])[0,1]:+.3f}')
    for t, al in PANEL.items():
        g = first_present(Xm, al)
        if g is None: continue
        tv = gene_z(Xm, g)
        rec = dict(cohort=nm, target=t, gene=g, in_centroid=int(g in dsym))
        for labx, ax in [('G', G), ('P', P)]:
            df = pd.concat([tv[nn].rename('y'), ax[nn].rename('x'), cov.loc[nn]], axis=1).dropna()
            m = sm.OLS(df.y, sm.add_constant(df.drop(columns='y'))).fit()
            ci = m.conf_int().loc['x']
            rec |= {f'b{labx}': float(m.params['x']), f'{labx}lo': float(ci[0]),
                    f'{labx}hi': float(ci[1]), f'p{labx}': float(m.pvalues['x'])}
        idx = [s for s in nn + ne if s in cov.index]
        df = pd.concat([tv[idx].rename('y'),
                        pd.Series({s: int(s in ne) for s in idx}, name='ne'),
                        cov.loc[idx]], axis=1).dropna()
        m = sm.OLS(df.y, sm.add_constant(df.drop(columns='y'))).fit()
        ci = m.conf_int().loc['ne']
        rec |= dict(bNE=float(m.params['ne']), NElo=float(ci[0]), NEhi=float(ci[1]),
                    pNE=float(m.pvalues['ne']))
        rows.append(rec)

T = pd.DataFrame(rows)
for k in ['G', 'P', 'NE']:
    T[f'fdr{k}'] = np.nan
    for nm in T.cohort.unique():
        i = T.cohort == nm
        T.loc[i, f'fdr{k}'] = multipletests(T.loc[i, f'p{k}'], method='fdr_bh')[1]
T.to_csv(f'{OUT}/atlas_clean.csv', index=False)
piv = T.pivot_table(index='target', columns='cohort',
                    values=['bG', 'fdrG', 'bP', 'fdrP', 'bNE', 'fdrNE'])
C = ['TCGA', 'IMvigor210']
def rep(t, k):
    try:
        return (all(piv.loc[t, (f'fdr{k}', c)] < 0.05 for c in C)
                and np.sign(piv.loc[t, (f'b{k}', C[0])]) == np.sign(piv.loc[t, (f'b{k}', C[1])]))
    except KeyError:
        return False
both = [t for t in piv.index if not piv.loc[t, ('bG', C)].isna().any()]
rG = [t for t in both if rep(t, 'G')]; rP = [t for t in both if rep(t, 'P')]
rNE = [t for t in both if rep(t, 'NE')]
print(f'\n=== {len(both)} đích có mặt ở CẢ HAI cohort, lặp lại (FDR<0,05 hai bên, cùng dấu) ===')
print(f'  trục G kiểu gen  : {len(rG):2d}/{len(both)}  {", ".join(sorted(rG)) or "—"}')
print(f'  trục P kiểu hình : {len(rP):2d}/{len(both)}  {", ".join(sorted(rP))}')
print(f'  bước nhảy NE-like: {len(rNE):2d}/{len(both)}  {", ".join(sorted(rNE))}')
print(f'\n  chỉ bước nhảy, KHÔNG dốc nào: '
      f'{", ".join(sorted(set(rNE) - set(rG) - set(rP))) or "—"}')
print(f'  có dốc kiểu hình VÀ bước nhảy: {", ".join(sorted(set(rNE) & set(rP))) or "—"}')
json.dump({'n_both': len(both), 'rep_genotype': sorted(rG), 'rep_phenotype': sorted(rP),
           'rep_ne_step': sorted(rNE), 'dropped_from_centroid': dsym},
          open(f'{OUT}/atlas_clean.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/atlas_clean.csv và .json')

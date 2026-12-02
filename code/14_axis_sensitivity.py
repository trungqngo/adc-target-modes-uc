"""Bước 14 — hai nhịp có phụ thuộc vào thang tự xây không?

Phản biện sẽ hỏi: thang NE transformation score là do nhóm tác giả tự dựng, vậy
hai nhịp có phải là sản phẩm của cách dựng thang? Bước này chạy lại CÙNG MỘT mô
hình trên ba trục khác nhau, trong đó hai trục không có bất kỳ đóng góp nào của
chúng tôi:

  A  thang 50 gen của bài                        (để đối chiếu)
  B  tương quan với tâm NE-like đồng thuận (Kamoun 2020) ĐÃ BỎ bốn gen đích
  C  điểm dấu ấn NE cuối: CHGA, CHGB, SYP, INSM1, ASCL1, NCAM1, SOX2

CẢNH BÁO QUAN TRỌNG: tâm đồng thuận gồm 857 gen, trong đó CÓ SEZ6, NECTIN4 và
TACSTD2. Dùng nguyên tâm đó làm trục thì ba đích này tự góp phần định nghĩa trục
của chính mình — vòng tròn. Vì vậy trục B ở đây được tính lại sau khi loại bốn
gen đích khỏi tâm trước khi lấy tương quan.

LƯU Ý VỀ VÒNG TRÒN: với trục C, hệ số của ĐÍCH MUỘN là một phần vòng tròn, vì
SEZ6 và DLL3 cùng thuộc chương trình thần kinh nội tiết với các dấu ấn dựng trục.
Hệ số của NECTIN-4 và TROP-2 thì KHÔNG vòng tròn — hai gen này không phải dấu ấn
NE — nên nhịp một là phần có thể đọc được ở cả ba trục.

Tiêu chí: TRẬT TỰ phải giữ nguyên (đích sớm giảm, đích muộn không giảm) ở cả ba.
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, REF, ADC_TARGETS, CAF, NE_MARKERS, LEV, z, rank_score, gene_z,
                 first_present, progression_score, proliferation, basal_luminal, banner)

DROP = ['NECTIN4', 'PVRL4', 'TACSTD2', 'SEZ6', 'DLL3']


def ne_centroid_cor(logx):
    """Tương quan với tâm NE-like, sau khi BỎ các gen đích khỏi tâm."""
    cent = pd.read_csv(f'{REF}/centroids_consensusMIBC.csv')
    cent['hgnc_symbol'] = cent['hgnc_symbol'].astype(str)
    cent = cent[~cent.hgnc_symbol.isin(DROP)]
    keep = [g for g in cent.hgnc_symbol if g in logx.index]
    c = cent.drop_duplicates('hgnc_symbol').set_index('hgnc_symbol').loc[keep, 'NE-like']
    x = logx.loc[keep]
    r = {}
    for s_ in x.columns:
        v = x[s_].values.astype(float)
        ok = ~np.isnan(v)
        r[s_] = np.corrcoef(v[ok], c.values[ok])[0, 1]
    print(f'  [trục B] tâm NE-like dùng {len(keep)} gen sau khi bỏ {DROP}')
    return pd.Series(r)

banner('Bước 14 — độ nhạy theo cách chọn trục')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
out, allp = {}, []

for name, X, cl, Sc in [('TCGA', d['tlog_sym'], d['t_cls'], r['TCGA']['scores']),
                        ('IMvigor210', d['ilog'], d['i_cls'], r['IMvigor210']['scores'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cl = cl.copy(); cl.index = cl.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    non = [s for s in X.columns if cl['consensusClass'].get(s) != 'NE-like']

    axes = {
        'A thang 50 gen (bài)':        z(progression_score(X))[non],
        'B tâm NE-like, bỏ gen đích':  z(ne_centroid_cor(X))[non],
        'C dấu ấn NE cuối':            z(rank_score(X, NE_MARKERS))[non],
    }
    prolif, bl, caf = proliferation(Sc)[non], basal_luminal(Sc)[non], rank_score(X, CAF)[non]
    print(f'\n=== {name}  (không-NE n={len(non)}) ===')
    print('tương quan giữa ba trục: ' + ', '.join(
        f'{a[0]}-{b[0]} {axes[a].corr(axes[b]):+.2f}'
        for a, b in [(list(axes)[0], list(axes)[1]), (list(axes)[0], list(axes)[2]),
                     (list(axes)[1], list(axes)[2])]))
    print(f'\n{"đích":9s}' + ''.join(f'{k.split()[0]:>26s}' for k in axes))
    for lab in ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3']:
        g = first_present(X, ADC_TARGETS[lab])
        if g is None:
            continue
        v, cells = gene_z(X, g), []
        for ax_name, ax in axes.items():
            df = pd.DataFrame({'y': v[non], 'ax': ax, 'prolif': prolif,
                               'bl': bl, 'caf': caf}).dropna()
            m = sm.OLS(df.y, sm.add_constant(df[['ax', 'prolif', 'bl', 'caf']])).fit()
            lo, hi = m.conf_int().loc['ax']
            cells.append(f'{m.params["ax"]:+.2f} ({lo:+.2f},{hi:+.2f})')
            allp.append(dict(cohort=name, target=lab, axis=ax_name,
                             beta=round(float(m.params['ax']), 2), lo=round(float(lo), 2),
                             hi=round(float(hi), 2), p=float(m.pvalues['ax'])))
        print(f'{lab:9s}' + ''.join(f'{c:>26s}' for c in cells))
    out[name] = {'n_non': len(non)}

T = pd.DataFrame(allp)
T['fdr'] = multipletests(T.p, method='fdr_bh')[1]
T.to_csv(f'{OUT}/axis_sensitivity.csv', index=False)

print('\n' + '-' * 78)
print('TRẬT TỰ có giữ nguyên không? (đích sớm: khoảng loại trừ 0 về phía âm;')
print('                             đích muộn: khoảng chứa 0)')
for (coh, ax), gp in T.groupby(['cohort', 'axis']):
    gp = gp.set_index('target')
    early_neg = all(gp.loc[t, 'hi'] < 0 for t in ['NECTIN4', 'TROP2'] if t in gp.index)
    late_ns = all(gp.loc[t, 'lo'] <= 0 <= gp.loc[t, 'hi'] for t in ['SEZ6', 'DLL3'] if t in gp.index)
    verdict = 'GIỮ' if early_neg else ('nhịp một không đạt' if not early_neg else '')
    if early_neg and not late_ns:
        verdict = 'GIỮ nhịp một; đích muộn cũng lệch (xem lưu ý vòng tròn)'
    print(f'  {coh:11s} {ax:28s} {verdict}')

json.dump({'rows': allp}, open(f'{OUT}/axis_sensitivity.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/axis_sensitivity.csv và .json (có cột fdr Benjamini-Hochberg)')

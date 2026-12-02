"""Bước 25 — đích ADC trên THANG MỚI (03b), hiệu chỉnh luminal RIÊNG.

Đây là phép thử quyết định. Trên thang cũ, NECTIN-4 giảm -0,34 (TCGA); thêm
Urothelial_luminal làm hiệp biến riêng thì còn +0,03 (p 0,58) — tức kết quả chủ lực
là "gen luminal hồi quy trên một điểm luminal". Thang mới tương quan với luminal
-0,44 (TCGA) / -0,24 (IMvigor) thay vì -0,57, và mọi mô hình dưới đây đều có
luminal là hiệp biến riêng. Nếu NECTIN-4 vẫn còn thì nó là kết quả thật.

Thang bậc hiệu chỉnh:
  M1  thô
  M2  + tăng sinh
  M3  + tăng sinh + đáy + luminal RIÊNG      <- số dùng trong bài
  M4  + M3 + mô đệm (CAF) + chỉ dấu biểu mô  <- kiểm soát pha loãng/độ tinh khiết
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import OUT, z, rank_score, gene_z, first_present, proliferation, banner, ADC_TARGETS

EPI = ['EPCAM', 'KRT7', 'KRT8', 'KRT18', 'KRT19', 'CDH1']
TAR = {'NECTIN-4': ['NECTIN4', 'PVRL4'], 'TROP-2': ['TACSTD2'], 'DLL3': ['DLL3'], 'SEZ6': ['SEZ6']}
LAD = {'M1': [], 'M2': ['prolif'], 'M3': ['prolif', 'basal', 'luminal'],
       'M4': ['prolif', 'basal', 'luminal', 'stroma', 'epi']}

banner('Bước 25 — đích ADC trên thang mới, luminal là hiệp biến riêng')
sig = json.load(open(f'{OUT}/_sig_clean_D.json'))
UP, DN = sig['up'], sig['dn']
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))


def run(name, Xm, clsm, Sc):
    Xm = Xm.copy(); Xm.columns = Xm.columns.astype(str)
    clsm = clsm.copy(); clsm.index = clsm.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    nn = [s for s in Xm.columns if clsm.get(s) != 'NE-like' and s in Sc.columns]
    ne = [s for s in Xm.columns if clsm.get(s) == 'NE-like']
    y = z(rank_score(Xm, UP) - rank_score(Xm, DN))
    cov = pd.DataFrame({'prolif': proliferation(Sc)[nn],
                        'basal': Sc.loc['Basal_squamous', nn],
                        'luminal': Sc.loc['Urothelial_luminal', nn],
                        'stroma': Sc.loc['Pan-F-TBRS (CAF TGFb)', nn],
                        'epi': rank_score(Xm, EPI)[nn]})
    print(f'\n{name}: không-NE n={len(nn)}, NE-like n={len(ne)}')
    out = {}
    for t, alias in TAR.items():
        g = first_present(Xm, alias)
        if g is None:
            print(f'  {t:9s} không có trong cohort'); continue
        tv = gene_z(Xm, g)
        row = {}
        for mk, cvs in LAD.items():
            D = pd.concat([y[nn].rename('score')] + ([cov[cvs]] if cvs else []), axis=1)
            df = pd.concat([tv[nn].rename('t'), D], axis=1).dropna()
            m = sm.OLS(df.t, sm.add_constant(df.drop(columns='t'))).fit()
            ci = m.conf_int().loc['score']
            row[mk] = dict(b=float(m.params['score']), lo=float(ci[0]), hi=float(ci[1]),
                           p=float(m.pvalues['score']))
        keep = 100 * row['M3']['b'] / row['M1']['b'] if row['M1']['b'] else float('nan')
        print(f'  {t:9s} M1 {row["M1"]["b"]:+.3f} | M2 {row["M2"]["b"]:+.3f} | '
              f'M3 {row["M3"]["b"]:+.3f} ({row["M3"]["lo"]:+.3f},{row["M3"]["hi"]:+.3f}) '
              f'p={row["M3"]["p"]:.1g} | M4 {row["M4"]["b"]:+.3f}   giữ {keep:.0f}% ở M3')
        # điểm cuối NE-like: so NE-like với khối u không-NE ở phân vị cao nhất của thang
        if ne:
            hi = y[nn].sort_values().index[-len(ne) * 5:]
            row['ne_vs_top'] = dict(ne=float(tv[ne].mean()), top=float(tv[hi].mean()),
                                    diff=float(tv[ne].mean() - tv[hi].mean()))
            print(f'            NE-like {tv[ne].mean():+.2f} vs 30 khối u thang cao nhất '
                  f'{tv[hi].mean():+.2f}  hiệu {row["ne_vs_top"]["diff"]:+.2f}')
        out[t] = row
    return out


R = {'TCGA': run('TCGA', d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores']),
     'IMvigor210': run('IMvigor210', d['ilog'], d['i_cls']['consensusClass'],
                       r['IMvigor210']['scores'])}

print('\n--- lặp lại ở cả hai cohort (M3, khoảng tin cậy không chứa 0) ---')
for t in TAR:
    a, b = R['TCGA'].get(t), R['IMvigor210'].get(t)
    if not a or not b: continue
    ok = lambda m: (m['lo'] > 0) == (m['hi'] > 0)
    rep = ok(a['M3']) and ok(b['M3']) and np.sign(a['M3']['b']) == np.sign(b['M3']['b'])
    print(f'  {t:9s} TCGA {a["M3"]["b"]:+.3f} ({a["M3"]["lo"]:+.3f},{a["M3"]["hi"]:+.3f})  '
          f'IMvigor {b["M3"]["b"]:+.3f} ({b["M3"]["lo"]:+.3f},{b["M3"]["hi"]:+.3f})  '
          f'-> {"LẶP LẠI" if rep else "KHÔNG lặp lại"}')
json.dump(R, open(f'{OUT}/targets_clean.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/targets_clean.json')

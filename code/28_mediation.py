"""Bước 28 — luminal là TRUNG GIAN hay GÂY NHIỄU? Phép thử quyết định null ở bước 25.

Nếu TP53/RB1 mất -> mất biệt hoá luminal -> mất NECTIN-4, thì luminal là TRUNG GIAN.
Hiệu chỉnh một biến trung gian XOÁ MẤT một tác động thật. Khi đó null ở bước 25
chỉ nghĩa "tác động đi QUA luminal", không nghĩa "không có tác động".
Nếu luminal là trục độc lập chỉ tình cờ tương quan với cả hai thì nó GÂY NHIỄU,
và hiệu chỉnh là đúng.

Dữ liệu cắt ngang không phân biệt được dứt khoát. Nhưng dùng KIỂU GEN (biến đổi
DNA) làm phơi nhiễm thay cho thang biểu hiện thì thứ tự nhân quả bảo vệ được:
đột biến/mất đoạn DNA nằm thượng nguồn mọi chương trình RNA, và biệt hoá luminal
không thể gây ra đột biến TP53/RB1. Phân rã:
  a   kiểu gen -> luminal
  b   luminal  -> đích  | kiểu gen
  c   kiểu gen -> đích              (toàn phần)
  c'  kiểu gen -> đích  | luminal   (trực tiếp)
  a*b phần đi qua luminal
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import OUT, z, rank_score, gene_z, first_present, proliferation, banner

TAR = {'NECTIN-4': ['NECTIN4', 'PVRL4'], 'TROP-2': ['TACSTD2'], 'DLL3': ['DLL3'], 'SEZ6': ['SEZ6']}
banner('Bước 28 — phân rã trung gian, phơi nhiễm = KIỂU GEN TP53/RB1')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb')); r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
R = {}

for nm, Xm, Sc, tp, rb in [
        ('TCGA', d['tlog_sym'], r['TCGA']['scores'], d['tp53'], d['rb1']),
        ('IMvigor210', d['ilog'], r['IMvigor210']['scores'], d['i_tp53'], d['i_rb1'])]:
    Xm = Xm.copy(); Xm.columns = Xm.columns.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    tp = tp.copy(); tp.index = tp.index.astype(str); rb = rb.copy(); rb.index = rb.index.astype(str)
    cl = pd.read_csv(f'{OUT}/cls_clean_{nm}.csv', index_col=0)['consensusClass']
    cl.index = cl.index.astype(str)
    nn = [s for s in Xm.columns if cl.get(s) != 'NE-like' and s in Sc.columns and s in tp.index]
    co = (tp[nn] & rb[nn]).astype(int)
    lum = Sc.loc['Urothelial_luminal', nn]
    base = pd.DataFrame({'prolif': proliferation(Sc)[nn], 'basal': Sc.loc['Basal_squamous', nn],
                         'stroma': Sc.loc['Pan-F-TBRS (CAF TGFb)', nn]})
    # a: kiểu gen -> luminal  (hiệu chỉnh tăng sinh/đáy/mô đệm, KHÔNG có luminal)
    ma = sm.OLS(lum, sm.add_constant(pd.concat([co.rename('co'), base], axis=1)).astype(float)).fit()
    a, pa = float(ma.params['co']), float(ma.pvalues['co'])
    cia = ma.conf_int().loc['co']
    print(f'\n{nm}: không-NE n={len(nn)}, đồng biến đổi n={int(co.sum())}')
    print(f'  [a] kiểu gen -> luminal: {a:+.3f} ({cia[0]:+.3f},{cia[1]:+.3f}) p={pa:.1g}'
          f'   {"<- phù hợp TRUNG GIAN" if pa < 0.05 and a < 0 else "<- không ủng hộ trung gian"}')
    row = {'a': dict(b=a, lo=float(cia[0]), hi=float(cia[1]), p=pa)}
    for t, al in TAR.items():
        g = first_present(Xm, al)
        if g is None: continue
        tv = gene_z(Xm, g)[nn]
        D = pd.concat([tv.rename('y'), co.rename('co'), lum.rename('lum'), base], axis=1).dropna()
        mc = sm.OLS(D.y, sm.add_constant(D[['co', 'prolif', 'basal', 'stroma']])).fit()
        md = sm.OLS(D.y, sm.add_constant(D[['co', 'lum', 'prolif', 'basal', 'stroma']])).fit()
        c, cp = float(mc.params['co']), float(mc.pvalues['co'])
        cd, cdp = float(md.params['co']), float(md.pvalues['co'])
        b, bp = float(md.params['lum']), float(md.pvalues['lum'])
        ind = a * b
        prop = 100 * ind / c if c else float('nan')
        cic, cid = mc.conf_int().loc['co'], md.conf_int().loc['co']
        print(f'  {t:9s} c {c:+.3f} ({cic[0]:+.3f},{cic[1]:+.3f}) p={cp:.1g}  ->  '
              f"c' {cd:+.3f} ({cid[0]:+.3f},{cid[1]:+.3f}) p={cdp:.1g}")
        print(f'            b(luminal) {b:+.3f} p={bp:.1g} | a*b {ind:+.3f} | '
              f'qua luminal {prop:.0f}% tác động toàn phần')
        row[t] = dict(c=c, c_lo=float(cic[0]), c_hi=float(cic[1]), c_p=cp,
                      cdir=cd, cd_lo=float(cid[0]), cd_hi=float(cid[1]), cd_p=cdp,
                      b=b, b_p=bp, indirect=ind, prop_mediated=prop)
    R[nm] = row

print('\n--- tác động TOÀN PHẦN của kiểu gen (c), hai cohort ---')
for t in TAR:
    x, y = R['TCGA'].get(t), R['IMvigor210'].get(t)
    if not x or not y: continue
    ok = lambda m, k: (m[f'{k}_lo'] > 0) == (m[f'{k}_hi'] > 0)
    rep = np.sign(x['c']) == np.sign(y['c']) and ok(x, 'c') and ok(y, 'c')
    repd = np.sign(x['cdir']) == np.sign(y['cdir']) and ok(x, 'cd') and ok(y, 'cd')
    print(f'  {t:9s} c  TCGA {x["c"]:+.3f}  IMvigor {y["c"]:+.3f}  '
          f'-> {"LẶP LẠI" if rep else "không"}   |   '
          f"c' TCGA {x['cdir']:+.3f}  IMvigor {y['cdir']:+.3f}  "
          f'-> {"LẶP LẠI" if repd else "không"}')
json.dump(R, open(f'{OUT}/mediation.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/mediation.json')

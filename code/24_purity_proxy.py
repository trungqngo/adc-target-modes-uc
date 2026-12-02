"""Bước 24 — thành phần mẫu: trục này có làm loãng tế bào biểu mô không?

Lý do phải làm: RNA khối u là HỖN HỢP (ung thư + miễn dịch + nguyên bào sợi + mạch).
Nếu tỷ lệ tế bào biểu mô giảm dọc trục, thì NECTIN-4 và TROP-2 — đều là gen biểu mô —
sẽ TRÔNG NHƯ giảm dù từng tế bào ung thư không đổi. Thuốc bám protein trên từng tế bào,
không bám tỷ lệ trong mẩu mô, nên nếu đúng vậy thì kết quả chính mất ý nghĩa điều trị.

[A] Kiểm tính đặc hiệu: miễn dịch, CAF, tân mạch, EMT và biểu mô cùng đi thế nào dọc
    trục KHI KHÔNG hiệu chỉnh CAF. Cùng tăng một mức = pha loãng, không phải sinh học.
[B] Bậc thang: thêm proxy hàm lượng biểu mô vào mô hình đích, xem β còn lại bao nhiêu.

Đầu ra: out/purity_proxy.json
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, CAF, ADC_TARGETS, z, rank_score, gene_z, first_present,
                 proliferation, basal_luminal, progression_score, banner)

# proxy hàm lượng biểu mô: gen cấu trúc, không phải gen đích, không nằm trong thang
EPI = ['EPCAM', 'KRT8', 'KRT18', 'CDH1', 'KRT19', 'KRT7']
PROBE = ['Pan-F-TBRS (CAF TGFb)', 'HALLMARK_ANGIOGENESIS',
         'HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION',
         'HALLMARK_INTERFERON_GAMMA_RESPONSE', 'HALLMARK_INFLAMMATORY_RESPONSE',
         'CD8_Teff (Mariathasan)', 'HALLMARK_TNFA_SIGNALING_VIA_NFKB']

banner('Bước 24 — proxy thành phần mẫu')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
out = {}

for name, X, cls, Sc in [('TCGA', d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores']),
                         ('IMvigor210', d['ilog'], d['i_cls']['consensusClass'], r['IMvigor210']['scores'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cls = cls.copy(); cls.index = cls.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    non = [s for s in X.columns if cls.get(s) != 'NE-like']
    prog = progression_score(X)
    prolif, bl = proliferation(Sc)[non], basal_luminal(Sc)[non]
    caf, epi = rank_score(X, CAF)[non], z(rank_score(X, EPI))[non]
    o = {}

    # ---- [A] tính đặc hiệu: KHÔNG hiệu chỉnh CAF ----
    print(f'\n--- {name}: [A] dọc trục, chỉ hiệu chỉnh tăng sinh + đáy-luminal')
    o['specificity'] = {}
    probes = {p: z(Sc.loc[p]) for p in PROBE if p in Sc.index}
    probes['EPITHELIAL proxy'] = epi.reindex(X.columns)
    for p, y in probes.items():
        df = pd.DataFrame({'y': y[non], 'prog': prog[non],
                           'prolif': prolif, 'bl': bl}).dropna()
        m = sm.OLS(df.y, sm.add_constant(df[['prog', 'prolif', 'bl']])).fit()
        lo, hi = m.conf_int().loc['prog']
        o['specificity'][p] = [round(float(m.params['prog']), 2),
                               round(float(lo), 2), round(float(hi), 2)]
        print(f'   {p[:44]:44s} {m.params["prog"]:+5.2f} ({lo:+.2f},{hi:+.2f})')

    # ---- [B] bậc thang trên bốn đích ----
    print(f'--- {name}: [B] bậc thang  M1 thô | M2 +prolif+bl | M3 +CAF | M4 +biểu mô')
    o['ladder'] = {}
    for lab in ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3']:
        g = first_present(X, ADC_TARGETS[lab])
        if g is None:
            continue
        y = gene_z(X, g)
        base = pd.DataFrame({'y': y[non], 'prog': prog[non], 'prolif': prolif,
                             'bl': bl, 'caf': caf, 'epi': epi}).dropna()
        bs = []
        for cols in [['prog'], ['prog', 'prolif', 'bl'],
                     ['prog', 'prolif', 'bl', 'caf'],
                     ['prog', 'prolif', 'bl', 'caf', 'epi']]:
            m = sm.OLS(base.y, sm.add_constant(base[cols])).fit()
            bs.append(round(float(m.params['prog']), 2)); last = m
        lo, hi = last.conf_int().loc['prog']
        keep = round(100 * bs[3] / bs[2], 0) if bs[2] else np.nan
        o['ladder'][lab] = dict(M1=bs[0], M2=bs[1], M3=bs[2], M4=bs[3],
                                M4_lo=round(float(lo), 2), M4_hi=round(float(hi), 2),
                                p=float(last.pvalues['prog']), keep_pct=keep)
        print(f'   {lab:9s} {bs[0]:+6.2f}{bs[1]:+8.2f}{bs[2]:+8.2f}{bs[3]:+8.2f}  '
              f'({lo:+.2f},{hi:+.2f})  giữ {keep:.0f}%')
    out[name] = o

json.dump(out, open(f'{OUT}/purity_proxy.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/purity_proxy.json')

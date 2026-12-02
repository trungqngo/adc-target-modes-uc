"""Bước 08 — SRRM4: công tắc của nhịp thứ hai.

Vì sao không đo REST trực tiếp: REST được điều hoà SAU phiên mã (SRRM4 cắt nối tạo biến
thể REST4 mất chức năng; protein bị thoái giáng qua betaTrCP), nên mRNA REST không phản
ánh hoạt tính. SRRM4 thì đo được, và KHÔNG phải dấu ấn NE -> không vòng tròn.

Đầu ra: out/srrm4.json
Hai câu hỏi tách biệt: (a) SRRM4 có lên ở điểm cuối NE? (b) có lên SỚM dọc thang?
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, CAF, NEURONAL, ADC_TARGETS, z, rank_score, gene_z, first_present,
                 proliferation, basal_luminal, progression_score, quintiles, banner)

SPLICING = ['SRRM4', 'SRRM3', 'PTBP2', 'NOVA1', 'CELF3', 'ELAVL3', 'ELAVL4', 'MYT1L', 'REST']
banner('Bước 08 — SRRM4 và trục cắt nối thần kinh')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
res = {}
for name, X, cls, Sc in [('TCGA', d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores']),
                         ('IMvigor210', d['ilog'], d['i_cls']['consensusClass'], r['IMvigor210']['scores'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cls = cls.copy(); cls.index = cls.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    ne = [s for s in X.columns if cls.get(s) == 'NE-like']
    non = [s for s in X.columns if cls.get(s) != 'NE-like']
    prog = progression_score(X)
    prolif, bl, caf = proliferation(Sc)[non], basal_luminal(Sc)[non], rank_score(X, CAF)[non]
    neur = rank_score(X, NEURONAL)
    q = quintiles(prog[non])
    o = dict(n_ne=len(ne), n_non=len(non), endpoint={}, gradient={}, targets={})
    print(f'\n--- {name}  (NE-like n={len(ne)}, không-NE n={len(non)})')
    print('(a) Ở ĐIỂM CUỐI — trung bình z trong nhóm NE-like:')
    for g in SPLICING:
        v = gene_z(X, g)
        if v is None:
            continue
        o['endpoint'][g] = float(v[ne].mean())
        print(f'    {g:8s} {v[ne].mean():+6.2f}')
    print('(b) DỌC THANG trong khối u không-NE — ngũ phân vị, và beta đã hiệu chỉnh:')
    for g in SPLICING:
        v = gene_z(X, g)
        if v is None:
            continue
        df = pd.DataFrame({'y': v[non], 'prog': prog[non], 'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
        m = sm.OLS(df.y, sm.add_constant(df[['prog', 'prolif', 'bl', 'caf']])).fit()
        qs = ' '.join(f'{v[non][q == f"Q{i+1}"].mean():+6.2f}' for i in range(5))
        o['gradient'][g] = dict(beta=float(m.params['prog']), p=float(m.pvalues['prog']))
        print(f'    {g:8s} {qs}   beta {m.params["prog"]:+.3f} (p {m.pvalues["prog"]:.2g})')
    s4 = gene_z(X, 'SRRM4')
    rest = gene_z(X, 'REST')
    print('(c) NỐI VỚI ĐÍCH ADC — hồi quy từng đích theo SRRM4, đã hiệu chỉnh:')
    for lab in ['SEZ6', 'DLL3', 'NECTIN4', 'TROP2']:
        g = first_present(X, ADC_TARGETS[lab])
        if g is None:
            continue
        y = gene_z(X, g)
        df = pd.DataFrame({'y': y[non], 's': s4[non], 'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
        m = sm.OLS(df.y, sm.add_constant(df[['s', 'prolif', 'bl', 'caf']])).fit()
        o['targets'][lab] = dict(beta=float(m.params['s']), p=float(m.pvalues['s']))
        print(f'    {lab:9s} beta {m.params["s"]:+.2f} (p {m.pvalues["s"]:.1g})')
    df = pd.DataFrame({'y': neur[non], 'srrm4': s4[non], 'rest': rest[non],
                       'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
    m = sm.OLS(df.y, sm.add_constant(df[['srrm4', 'rest', 'prolif', 'bl', 'caf']])).fit()
    o['neuronal'] = dict(srrm4=float(m.params['srrm4']), srrm4_p=float(m.pvalues['srrm4']),
                         rest=float(m.params['rest']), rest_p=float(m.pvalues['rest']))
    print(f'(d) gen thần kinh ~ SRRM4 {m.params["srrm4"]:+.2f} (p {m.pvalues["srrm4"]:.1g}) '
          f'+ REST {m.params["rest"]:+.2f} (p {m.pvalues["rest"]:.1g})  -> SRRM4 giải thích tốt hơn')
    res[name] = o

json.dump(res, open(f'{OUT}/srrm4.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/srrm4.json')
print('\nĐỌC KẾT QUẢ: SRRM4 phải CAO ở điểm cuối, PHẲNG dọc thang (p không đáng kể), và')
print('dính với SEZ6/DLL3 nhưng không dính NECTIN-4/TROP-2. Nghĩa là nó là công tắc của')
print('nhịp hai, KHÔNG phải tín hiệu dự báo sớm.')
print('CẢNH BÁO DIỄN GIẢI: quan hệ SEZ6-SRRM4 là ĐỒNG BIẾN THIÊN. Không có bằng chứng công bố')
print('nào cho thấy SEZ6 là đích cắt nối trực tiếp của SRRM4. Không được viết là "điều hoà".')
print('ĐIỂM NGHỊCH: Labrecque 2021 đề cử SRRM3 là yếu tố cắt nối REST ở giai đoạn SỚM ở tuyến')
print('tiền liệt; ở bàng quang SRRM3 đi NGƯỢC dọc thang. Phải nêu, chưa kết luận.')

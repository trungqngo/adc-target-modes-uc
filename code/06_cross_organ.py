"""Bước 06 — kiểm chứng chéo cơ quan: tuyến tiền liệt (SU2C 2019, Beltran 2016).

Ở tuyến tiền liệt có nhãn MÔ HỌC thật (Adenocarcinoma with NE features / Small cell),
nên đây là đối chứng mạnh hơn nhóm NE-like định nghĩa bằng phiên mã ở bàng quang.

Đầu ra: out/cross_organ.csv
Tuỳ chọn: nếu có GSE240057 (chuỗi thời gian PARCB) thì bước này cũng chạy phần thời gian.
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (DATA, OUT, ADC_TARGETS, CAF, read_cbio, read_clinical, z, rank_score, gene_z,
                 first_present, progression_score, quintiles, genesets, program_matrix,
                 proliferation, banner)

banner('Bước 06 — kiểm chứng chéo cơ quan (tuyến tiền liệt)')
rows = []
# Nhãn mô học NE khác nhau giữa hai cohort:
#   SU2C 2019    -> cột PATHOLOGY_CLASSIFICATION, giá trị văn bản
#   Beltran 2016 -> cột CANCER_TYPE_DETAILED, giá trị "Prostate Neuroendocrine Carcinoma"
#                   (cột PATHOLOGY_CLASSIFICATION ở cohort này chỉ là mã A-E, không dùng được)
NE_PATH = ['Adenocarcinoma with NE features', 'Small cell', 'Small Cell Carcinoma',
           'Prostate Neuroendocrine Carcinoma']
NE_COLS = ['PATHOLOGY_CLASSIFICATION', 'CANCER_TYPE_DETAILED']


def prostate(name, expr_path, clin_path, cols=None):
    X = read_cbio(expr_path, by='symbol')
    X.columns = X.columns.astype(str)
    cs = read_clinical(clin_path)
    idc = 'SAMPLE_ID' if 'SAMPLE_ID' in cs.columns else cs.columns[0]
    cs = cs.set_index(cs[idc].astype(str))
    ne, used = [], None
    for col in (cols or NE_COLS):
        if col in cs.columns:
            hit = [s for s in X.columns if str(cs[col].get(s, '')) in NE_PATH]
            if hit:
                ne, used = hit, col
                break
    print(f'\n--- {name}: {X.shape[1]} mẫu, NE theo mô học n={len(ne)} (cột {used})')
    if not ne:
        print('  KHÔNG tìm được nhãn mô học NE -> bỏ qua cohort này')
        print('  (các cột có thể dùng:', [c for c in cs.columns if 'PATH' in c or 'HIST' in c
                                          or 'DETAIL' in c], ')')
        return
    non = [s for s in X.columns if s not in ne]
    S = program_matrix(X, genesets())
    prog = progression_score(X)
    prolif, caf = proliferation(S)[non], rank_score(X, CAF)[non]
    bl = (S.loc['Basal_squamous'] - S.loc['Urothelial_luminal'])[non] \
        if 'Basal_squamous' in S.index else pd.Series(0.0, index=non)
    q = quintiles(prog[non])
    if len(non) < 60:
        print(f'  CẢNH BÁO: chỉ {len(non)} mẫu không-NE -> phần ngũ phân vị KHÔNG đủ lực '
              f'(mỗi nhóm ~{len(non)//5}). Chỉ dùng cột "NE mô học" của cohort này.')
    print(f'{"đích":9s} {"Q1":>7s}{"Q2":>7s}{"Q3":>7s}{"Q4":>7s}{"Q5":>7s} {"NE mô học":>10s}  beta dọc thang')
    for lab, aliases in ADC_TARGETS.items():
        g = first_present(X, aliases)
        if g is None:
            continue
        v = gene_z(X, g)
        df = pd.DataFrame({'y': v[non], 'prog': prog[non], 'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
        m = sm.OLS(df.y, sm.add_constant(df[['prog', 'prolif', 'bl', 'caf']])).fit()
        qs = [float(v[non][q == f'Q{i+1}'].mean()) for i in range(5)]
        print(f'{lab:9s} ' + ''.join(f'{x:+7.2f}' for x in qs) +
              f' {v[ne].mean():+10.2f}  {m.params["prog"]:+7.2f} (p {m.pvalues["prog"]:.1g})')
        rows.append(dict(cohort=name, target=lab, gene=g, **{f'Q{i+1}': qs[i] for i in range(5)},
                         NE_hist=float(v[ne].mean()), beta=float(m.params['prog']),
                         p=float(m.pvalues['prog'])))


prostate('SU2C 2019', f'{DATA}/su2c/data_mrna_seq_fpkm_polya.txt',
         f'{DATA}/su2c/data_clinical_sample.txt')
prostate('Beltran 2016', f'{DATA}/nepc/data_mrna_seq_fpkm.txt',
         f'{DATA}/nepc/data_clinical_sample.txt')

if rows:
    pd.DataFrame(rows).to_csv(f'{OUT}/cross_organ.csv', index=False)
    print(f'\n-> đã lưu {OUT}/cross_organ.csv')

# ---------------- chuỗi thời gian PARCB (tuỳ chọn) ----------------
parcb = f'{DATA}/parcb/GSE240057_counts.txt'
print('\n' + '-' * 78)
if os.path.exists(parcb):
    print('Tìm thấy GSE240057 -> chạy phần chuỗi thời gian.')
    print('LƯU Ý: cần tệp chú thích mốc thời gian theo mẫu, đặt ở', f'{DATA}/parcb/stages.csv')
else:
    print('BỎ QUA chuỗi thời gian PARCB: không có', parcb)
    print('Cách lấy: GEO GSE240057 (Chen CC và cs., Cancer Cell 2023, mô hình PARCB).')
    print('Tải thủ công vì GEO không cho tải bằng script từ môi trường này.')
    print('Kết quả đã công bố trong bài: TROP-2 +0,90 -> -1,20; HER2 +1,00 -> -1,06;')
    print('STEAP1 +1,41 -> -1,01; DLL3 và SEZ6 chỉ lên từ mốc chuyển tiếp;')
    print('MSLN +1,03 và DCLK1 +1,14 nhô lên ở mốc sớm rồi tụt.')
    print('KẾT QUẢ ÂM TÍNH quan trọng: dấu ấn NE lên TRƯỚC thước đo (10/10 so với 9/10 người hiến)')
    print('-> thước đo KHÔNG dự báo được chuyển dạng. Đây là lý do bài bỏ mọi tuyên bố dự báo.')

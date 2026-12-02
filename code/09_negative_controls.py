"""Bước 09 — các kết quả ÂM TÍNH và đối chứng vòng tròn.

Phần này quan trọng không kém phần dương tính: nó cho thấy những hướng đã thử và
đã tự bác bỏ, kèm lý do. Bốn mục:

  A. Vòng tròn của bộ "đích REST"  -> vì sao con số +4,85 không được đọc là cơ chế REST
  B. Trục Hippo/YAP                -> giảm, nhưng giảm y hệt ở tuyến tiền liệt, và đã công bố
  C. Giả thuyết "cảm nhận cơ học"  -> bộ gen bị gen thần kinh làm nhiễu; PIEZO1 đi NGƯỢC
  D. Giả thuyết tạng rỗng (GI)     -> KHÔNG kết luận được, vì nhóm NE ở GI phải tự định nghĩa
                                      bằng chính điểm NE lõi (vòng tròn)

Đầu ra: out/negative_controls.json
"""
import os, sys, pickle, json, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (DATA, OUT, CAF, NEURONAL, NE_MARKERS, genesets, read_cbio, z, rank_score,
                 gene_z, program_matrix, proliferation, match_by_proliferation, banner)

banner('Bước 09 — kết quả âm tính và đối chứng vòng tròn')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
G = genesets()
out = {}

# ------------------------------------------------- A. vòng tròn của bộ đích REST
print('\n[A] ĐỐI CHỨNG VÒNG TRÒN — bộ "đích REST" đo cái gì?')
rest_set = G['REST_targets_repressed']
ne_core = G['NE_core (CHGA/SYP/INSM1...)']
ov = sorted(set(rest_set) & set(ne_core))
print(f'  bộ có {len(rest_set)} gen: {", ".join(sorted(rest_set))}')
print(f'  chồng lấp trực tiếp với NE lõi: {len(ov)} gen ({", ".join(ov)})')
print(f'  {len(rest_set) - len(ov)} gen còn lại đều là gen chế tiết/thần kinh')
print('  => bộ này ĐO LẠI kiểu hình NE, không đo hoạt tính REST. Mọi con số từ nó không')
print('     được trình bày như cơ chế REST. Dùng SRRM4 (bước 08) thay thế.')
out['A_rest_circularity'] = dict(n_set=len(rest_set), genes=sorted(rest_set),
                                 overlap_ne_core=ov, n_overlap=len(ov))

# ------------------------------------------------- B+C. Hippo và cơ học
MECH_EPI = ['PIEZO1', 'TRPV4', 'TRPC1', 'TMEM63B']           # cảm biến cơ học của biểu mô
MECH_NEU = ['PIEZO2', 'ASIC1', 'ASIC2', 'ASIC3', 'KCNK2', 'KCNK4', 'TRPA1']  # kênh kiểu neuron
HIPPO = ['YAP1', 'WWTR1', 'TEAD1', 'TEAD4', 'LATS1', 'LATS2', 'STK3', 'STK4', 'NF2', 'SAV1',
         'MOB1A', 'AMOT', 'AMOTL2', 'CCN2', 'CCN1', 'ANKRD1', 'THBS1', 'AXL', 'CAV1']
hm = {}
for name, X, cls, Sc in [('TCGA', d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores']),
                         ('IMvigor210', d['ilog'], d['i_cls']['consensusClass'], r['IMvigor210']['scores'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cls = cls.copy(); cls.index = cls.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    ne = [s for s in X.columns if cls.get(s) == 'NE-like']
    rest_s = [s for s in X.columns if cls.get(s) != 'NE-like']
    prolif = proliferation(Sc)
    ctl = match_by_proliferation(prolif[ne].values, prolif[rest_s], k=5)
    o = {}
    print(f'\n[B] TRỤC HIPPO — {name} (sau ghép cặp theo tăng sinh)')
    for g in ['YAP1', 'WWTR1', 'LATS1', 'LATS2', 'MOB1A']:
        v = gene_z(X, g)
        if v is None:
            continue
        o[g] = float(v[ne].mean() - v[ctl].mean())
        print(f'    {g:8s} {o[g]:+6.2f}')
    print('    => YAP1 thấp là đặc điểm ĐÃ BIẾT của u NE (YAP1 là một trong bốn phân nhóm SCLC),')
    print('       và giảm tương đương ở tuyến tiền liệt -> không đặc hiệu tạng rỗng.')
    print(f'\n[C] "CẢM NHẬN CƠ HỌC" — {name}: bộ gen tách làm hai nửa đi NGƯỢC nhau')
    e = rank_score(X, MECH_EPI)
    n_ = rank_score(X, MECH_NEU)
    o['mech_epithelial'] = float(e[ne].mean() - e[ctl].mean())
    o['mech_neuronal'] = float(n_[ne].mean() - n_[ctl].mean())
    p1 = gene_z(X, 'PIEZO1')
    o['PIEZO1'] = float(p1[ne].mean() - p1[ctl].mean()) if p1 is not None else None
    print(f'    kênh kiểu neuron (PIEZO2, ASIC1-3, KCNK2/4, TRPA1) {o["mech_neuronal"]:+.2f}')
    print(f'    cảm biến cơ học biểu mô (PIEZO1, TRPV4, TRPC1, TMEM63B) {o["mech_epithelial"]:+.2f}')
    print(f'    PIEZO1 riêng {o["PIEZO1"]:+.2f}  -> ĐI NGƯỢC giả thuyết')
    print('    => tín hiệu "cơ học" là gen thần kinh mang nhãn cơ học. Giả thuyết bị bác bỏ.')
    hm[name] = o
out['BC_hippo_mechano'] = hm

# ------------------------------------------------- D. tạng rỗng đường tiêu hoá
print('\n[D] GIẢ THUYẾT TẠNG RỖNG (dạ dày, đại trực tràng, thực quản)')
print('    CẢNH BÁO THIẾT KẾ: các cohort này là adenocarcinoma, KHÔNG có nhãn mô học NE.')
print('    Muốn có nhóm NE thì phải cắt ngưỡng bằng chính điểm NE lõi — tức là định nghĩa')
print('    nhóm bằng cùng thứ sẽ đem đi kiểm định. Đó là LỖI VÒNG TRÒN, nên kết quả dưới đây')
print('    KHÔNG diễn giải được và KHÔNG được đưa vào bài như bằng chứng.')
gi = {}
for sub, label in [('stad', 'dạ dày'), ('coadread', 'đại trực tràng'), ('esca', 'thực quản')]:
    p = f'{DATA}/gi/{sub}/data_mrna_seq_v2_rsem.txt'
    if not os.path.exists(p):
        print(f'    bỏ qua {label}: không có {p}')
        continue
    X = read_cbio(p, by='symbol')
    S = program_matrix(X, G)
    s = S.loc['NE_core (CHGA/SYP/INSM1...)']
    n = max(5, int(round(0.02 * X.shape[1])))
    ne = list(s.sort_values(ascending=False).index[:n])     # <-- chính chỗ vòng tròn
    rest_s = [c for c in X.columns if c not in ne]
    prolif = proliferation(S)
    ctl = match_by_proliferation(prolif[ne].values, prolif[rest_s], k=5)
    row = {k: float(S.loc[k][ne].mean() - S.loc[k][ctl].mean())
           for k in ['HALLMARK_PANCREAS_BETA_CELLS', 'HALLMARK_HEDGEHOG_SIGNALING',
                     'NE_core (CHGA/SYP/INSM1...)']}
    gi[label] = dict(n_samples=int(X.shape[1]), n_ne_threshold=n, **row)
    print(f'    {label:14s} n={X.shape[1]:4d}, NE cắt ngưỡng n={n:3d} | '
          f'tế bào beta tuỵ {row["HALLMARK_PANCREAS_BETA_CELLS"]:+.2f}, '
          f'Hedgehog {row["HALLMARK_HEDGEHOG_SIGNALING"]:+.2f}, '
          f'NE lõi {row["NE_core (CHGA/SYP/INSM1...)"]:+.2f} (<- bằng chính tiêu chí chọn)')
print('    => cột "NE lõi" cao chỉ xác nhận quy tắc chọn mẫu. Muốn thử lại giả thuyết này')
print('       phải có cohort u thần kinh nội tiết dạ dày-ruột CÓ XÁC NHẬN MÔ HỌC.')
out['D_hollow_organ'] = gi

# ------------------------------------------------- tóm tắt
print('\n' + '-' * 78)
print('BỐN KẾT QUẢ ÂM TÍNH ĐÃ CÔNG BỐ TRONG BÀI:')
print(' 1. Thước đo KHÔNG đi trước danh tính NE (chuỗi thời gian PARCB, bước 06).')
print(' 2. Xác nhận ở mức không gian THẤT BẠI: bảng Xenium 5K thiếu NECTIN4/TACSTD2;')
print('    Visium FFPE quá nông. Lần đầu ra 19,1% rồi tự bác bỏ bằng đối chứng ACTB/B2M.')
print(' 3. Giả thuyết tạng rỗng: không kết luận được (mục D).')
print(' 4. Cơ chế cơ học qua Hippo: không có gì khác biệt (mục B, C).')
json.dump(out, open(f'{OUT}/negative_controls.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/negative_controls.json')

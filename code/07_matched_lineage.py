"""Bước 07 — tách chương trình đặc hiệu dòng NE khỏi chương trình của độ ác.

Vấn đề: phần lớn thứ phân biệt NE với carcinoma niệu nói chung chỉ là độ ác (tăng sinh).
Cách giải: mỗi khối u NE ghép với 5 khối u không-NE GẦN NHẤT theo điểm tăng sinh, rồi
so hai nhóm. Chương trình nào còn lại sau ghép cặp là đặc hiệu dòng tế bào; chương trình
nào co ngót là độ ác.

Đầu ra: out/matched_lineage.csv  (cột: chưa ghép / đã ghép / % co ngót, cho hai cohort)
Kiểm tra nội bộ: sau ghép cặp, điểm tăng sinh hai nhóm phải gần bằng nhau.
"""
import os, sys, pickle, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import OUT, proliferation, match_by_proliferation, matched_contrast, banner

banner('Bước 07 — dòng tế bào so với độ ác (ghép cặp theo tăng sinh)')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
res = {}
for name, cls, Sc in [('TCGA', d['t_cls']['consensusClass'], r['TCGA']['scores']),
                      ('IMvigor210', d['i_cls']['consensusClass'], r['IMvigor210']['scores'])]:
    cls = cls.copy(); cls.index = cls.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    ne = [s for s in Sc.columns if cls.get(s) == 'NE-like']
    rest = [s for s in Sc.columns if cls.get(s) != 'NE-like']
    prolif = proliferation(Sc)
    ctl = match_by_proliferation(prolif[ne].values, prolif[rest], k=5)
    print(f'\n--- {name}: NE n={len(ne)}, đối chứng đã ghép n={len(ctl)}')
    print(f'  KIỂM TRA  tăng sinh: NE {prolif[ne].mean():+.2f} so với đối chứng đã ghép '
          f'{prolif[ctl].mean():+.2f}  (so với toàn bộ không-NE: {prolif[rest].mean():+.2f})')
    un = matched_contrast(Sc, ne, rest)['diff']
    mt = matched_contrast(Sc, ne, ctl)
    T = pd.DataFrame({'chua_ghep': un, 'da_ghep': mt['diff'], 'p': mt['p']})
    T['co_ngot_pct'] = np.where(un.abs() > 0.3, (1 - mt['diff'].abs() / un.abs()) * 100, np.nan)
    res[name] = T

M = pd.concat({k: v for k, v in res.items()}, axis=1)
M.columns = ['_'.join(c) for c in M.columns]
M['same_sign_matched'] = np.sign(M['TCGA_da_ghep']) == np.sign(M['IMvigor210_da_ghep'])
M['min_abs_matched'] = M[['TCGA_da_ghep', 'IMvigor210_da_ghep']].abs().min(axis=1)
M = M.sort_values('min_abs_matched', ascending=False)
M.to_csv(f'{OUT}/matched_lineage.csv')

print('\nSỐNG SÓT sau ghép cặp, cùng chiều ở hai cohort (đặc hiệu dòng NE):')
surv = M[(M.same_sign_matched) & (M['TCGA_da_ghep'] > 0.8) & (M['IMvigor210_da_ghep'] > 0.8)]
print(surv[['TCGA_da_ghep', 'IMvigor210_da_ghep']].round(2).head(12).to_string())
print('\nCO NGÓT nhiều nhất (tưởng là NE, thật ra là độ ác):')
shr = M[(M['TCGA_chua_ghep'].abs() > 1.0)].sort_values('TCGA_co_ngot_pct', ascending=False)
print(shr[['TCGA_chua_ghep', 'TCGA_da_ghep', 'TCGA_co_ngot_pct']].round(2).head(10).to_string())
print(f'\n-> đã lưu {OUT}/matched_lineage.csv')
print('\nGIỚI HẠN: chỉ 6 khối u NE mỗi cohort; ghép cặp làm GIẢM chứ không xoá hết nhiễu độ ác.')
print('CẢNH BÁO: hàng "REST_targets_repressed" trong tệp này KHÔNG được đọc là cơ chế REST —')
print('bộ gen đó chồng lấp với NE lõi (xem bước 09, phần đối chứng vòng tròn).')

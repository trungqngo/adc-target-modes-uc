"""Bước 13 — kiểm tra biên độ thật của trục đáy-luminal ở ba cohort.

Vì sao cần: kết luận "không có nhịp một trước khi xâm nhập" dựa vào việc không
phát hiện được sự giảm đích ở cohort không xâm nhập cơ. Nhưng nếu ở cohort đó
bản sắc luminal gần như không biến thiên, thì chuẩn hoá z sẽ biến nhiễu thành
biến thiên biểu kiến, và beta đo quan hệ giữa các nhiễu. Phải xem biên độ THÔ.

Cả ba cohort cắt về CÙNG tập gen trước khi xếp hạng, nếu không thang phần trăm
không so sánh được.
"""
import os, sys, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import DATA, read_cbio, genesets, banner

banner('Bước 13 — biên độ trục đáy-luminal')
G = genesets()
ALIAS = {'PVRL4': 'NECTIN4'}

def load(path, by='symbol'):
    X = read_cbio(path, by=by)
    X = X.rename(index=ALIAS)
    return X[~X.index.duplicated()]

Xt = load(f'{DATA}/tcga2017/data_mrna_seq_v2_rsem.txt')
Xu = load(f'{DATA}/utuc/data_mrna_seq_rpkm.txt')
UROMOL = os.environ.get('UROMOL_ROOT', os.path.expanduser('~/uromol-data'))
Xn = pd.read_csv(f'{UROMOL}/csv/Gene_expression_matrix.csv.gz', index_col=0)
Xn = Xn[~Xn.index.duplicated()]

common = sorted(set(Xt.index) & set(Xu.index) & set(Xn.index))
print(f'tập gen chung của ba cohort: {len(common)}')

def axis(X, label):
    X = X.loc[common]
    P = X.rank(axis=0, pct=True)
    def sp(gs):
        g = [x for x in gs if x in P.index]
        return P.loc[g].mean()
    bl = sp(G['Basal_squamous']) - sp(G['Urothelial_luminal'])
    n4, t2 = P.loc['NECTIN4'], P.loc['TACSTD2']
    print(f'\n[{label}]  n = {X.shape[1]}')
    print(f'  trục đáy-luminal : SD {bl.std():.4f} | khoảng 10-90% {bl.quantile(.9)-bl.quantile(.1):.4f} '
          f'| min {bl.min():+.3f} max {bl.max():+.3f}')
    print(f'  NECTIN-4 (thứ hạng): SD {n4.std():.4f} | khoảng 10-90% {n4.quantile(.9)-n4.quantile(.1):.4f}')
    print(f'  TROP-2   (thứ hạng): SD {t2.std():.4f} | khoảng 10-90% {t2.quantile(.9)-t2.quantile(.1):.4f}')
    return bl.std(), n4.std(), t2.std()

a = axis(Xt, 'TCGA — xâm nhập cơ')
b = axis(Xu, 'UTUC — xâm nhập, niệu đường trên')
c = axis(Xn, 'UROMOL — KHÔNG xâm nhập cơ')

print('\n' + '-' * 70)
print('Tỷ lệ biên độ so với TCGA (1,00 = bằng TCGA):')
for lab, v in [('UTUC', b), ('UROMOL', c)]:
    print(f'  {lab:7s} trục {v[0]/a[0]:.2f} | NECTIN-4 {v[1]/a[1]:.2f} | TROP-2 {v[2]/a[2]:.2f}')
print('\nĐọc kết quả: nếu UROMOL ở mức ~1,00 thì việc không thấy giảm là một kết quả âm thật.')
print('Nếu thấp hơn nhiều (ví dụ <0,6) thì một phần là do không có gì để giảm.')

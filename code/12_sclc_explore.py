"""Bước 12 (thăm dò) — SCLC: kiểm tra liên hệ SRRM4 với đích muộn ở mô có lực thống kê.

Lý do: trong bài, liên hệ SRRM4 với SEZ6 và DLL3 neo vào 6 khối u NE-like mỗi cohort bàng
quang. SCLC cho 81 khối u NE có xác nhận mô học, và chính là mô mà tarlatamab (DLL3) và
ABBV-706 (SEZ6) đang được dùng. Câu hỏi ở đây KHÁC câu hỏi trong bài:
  - Bài hỏi: SRRM4 có bật đích muộn trong lúc chuyển dạng không?
  - Ở đây hỏi: trong các khối u ĐÃ là NE, SRRM4 có đi cùng mức đích muộn không?
Câu thứ hai không chứng minh câu thứ nhất, nhưng nếu nó sai thì câu thứ nhất khó đứng.

Cũng giải quyết điểm nghịch SRRM3/SRRM4 (Labrecque 2021) ở mô NE kinh điển.
Nguồn: sclc_ucologne_2015 (George và cs., Nature 2015), FPKM.
"""
import os, sys, json, numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import DATA, OUT, read_cbio, z, rank_score, gene_z, genesets, banner

banner('Bước 12 — SCLC (thăm dò)')
X = read_cbio(f'{DATA}/lung/data_mrna_seq_fpkm.txt', by='symbol')
X = X[~X.index.duplicated()]
X = X.rename(index={'PVRL4': 'NECTIN4'})
X = X[~X.index.duplicated()]
print(f'{X.shape[0]} gen × {X.shape[1]} khối u SCLC')
G = genesets()
P = X.rank(axis=0, pct=True)
prolif = z(z(rank_score(X, G['HALLMARK_E2F_TARGETS'])) + z(rank_score(X, G['HALLMARK_G2M_CHECKPOINT'])))

print('\n[1] MỨC BIỂU HIỆN (thứ hạng phần trăm trong mẫu, trung vị)')
for g in ['DLL3', 'SEZ6', 'NECTIN4', 'TACSTD2', 'SRRM4', 'SRRM3', 'ASCL1', 'NEUROD1', 'POU2F3', 'YAP1']:
    if g in P.index:
        print(f'   {g:9s} {P.loc[g].median():.3f}')
print('   -> đối chiếu bàng quang: DLL3 và SEZ6 ở đáy trong u không-NE, cao ở NE-like')

print('\n[2] SRRM3 HAY SRRM4 CHIẾM ƯU THẾ Ở MÔ NE KINH ĐIỂN?')
a, b = P.loc['SRRM4'], P.loc['SRRM3']
print(f'   SRRM4 trung vị {a.median():.3f} | SRRM3 trung vị {b.median():.3f}')
print(f'   số mẫu SRRM4 > SRRM3: {(a > b).sum()}/{len(a)}')
print(f'   rho(SRRM4, SRRM3) = {stats.spearmanr(a, b)[0]:+.2f}')

print('\n[3] ĐÍCH MUỘN ~ SRRM4, trong 81 khối u ĐÃ là NE')
print('    (hiệu chỉnh tăng sinh và trục ASCL1, vì DLL3 vốn gắn với ASCL1)')
ascl1 = gene_z(X, 'ASCL1')
out = {}
print(f'   {"đích":9s}{"β":>8s}{"95% CI":>22s}{"p":>9s}  {"rho thô":>9s}')
for g in ['SEZ6', 'DLL3', 'NECTIN4', 'TACSTD2']:
    if g not in X.index:
        continue
    y, s4 = gene_z(X, g), gene_z(X, 'SRRM4')
    d = pd.DataFrame({'y': y, 's': s4, 'prolif': prolif, 'ascl1': ascl1}).dropna()
    m = sm.OLS(d.y, sm.add_constant(d[['s', 'prolif', 'ascl1']])).fit()
    ci = m.conf_int().loc['s']
    rho = stats.spearmanr(d.y, d.s)[0]
    print(f'   {g:9s}{m.params["s"]:+8.2f}   ({ci[0]:+.2f} đến {ci[1]:+.2f}){m.pvalues["s"]:9.3f}  {rho:+9.2f}')
    out[g] = dict(beta=round(float(m.params['s']), 2), lo=round(float(ci[0]), 2),
                  hi=round(float(ci[1]), 2), p=float(m.pvalues['s']), rho=round(float(rho), 2))

print('\n[4] ĐỐI CHỨNG: cùng mô hình nhưng thay SRRM4 bằng SRRM3')
for g in ['SEZ6', 'DLL3']:
    y, s3 = gene_z(X, g), gene_z(X, 'SRRM3')
    d = pd.DataFrame({'y': y, 's': s3, 'prolif': prolif, 'ascl1': ascl1}).dropna()
    m = sm.OLS(d.y, sm.add_constant(d[['s', 'prolif', 'ascl1']])).fit()
    ci = m.conf_int().loc['s']
    print(f'   {g:9s}{m.params["s"]:+8.2f}   ({ci[0]:+.2f} đến {ci[1]:+.2f}){m.pvalues["s"]:9.3f}')
    out.setdefault('srrm3', {})[g] = dict(beta=round(float(m.params['s']), 2), p=float(m.pvalues['s']))

json.dump(out, open(f'{OUT}/sclc_explore.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/sclc_explore.json')
print('\nGIỚI HẠN: cohort toàn SCLC, không có thành phần tuyến để dựng trục. Đây là câu hỏi')
print('trong-nhóm-NE, không phải kiểm chứng trật tự hai nhịp.')

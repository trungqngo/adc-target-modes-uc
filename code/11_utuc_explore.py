"""Bước 11 (thăm dò) — UTUC: ung thư biểu mô niệu đường trên.

CẢNH BÁO LỰC THỐNG KÊ, nêu trước khi xem số: chỉ 32 mẫu có RNA-seq, trong đó 7 ca đột biến
TP53, 1 ca RB1, và 1 ca đồng biến đổi. Không mẫu nào có thành phần NE. Vì vậy:
  - KHÔNG kiểm chứng được neo kiểu gen (cần TP53+RB1).
  - KHÔNG có điểm cuối NE để đối chiếu.
Mọi con số dưới đây là thăm dò, không đưa vào bài.

Nguồn: utuc_cornell_baylor_mdacc_2019 (Robinson và cs., Nat Commun 2019), RPKM.
Chạy:  python3 11_utuc_explore.py
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (DATA, OUT, ADC_TARGETS, CAF, NE_MARKERS, genesets, read_cbio, z, rank_score,
                 gene_z, first_present, program_matrix, proliferation, basal_luminal,
                 progression_score, consensus_class, banner)

banner('Bước 11 — UTUC (thăm dò, n nhỏ)')
U = read_cbio(f'{DATA}/utuc/data_mrna_seq_rpkm.txt', by='symbol')
U = U[~U.index.duplicated()]
print(f'{U.shape[0]} gen × {U.shape[1]} mẫu')

cls, ng = consensus_class(U, gene_id='hgnc_symbol')
print(f'\n[1] PHÂN NHÓM ĐỒNG THUẬN ({ng} gen centroid khớp)')
print(cls.consensusClass.value_counts(dropna=False).to_string())
print('  đối chiếu y văn: UTUC giàu LumP hơn MIBC (Fontugne 2023: LumP 57,2% ở UTUC >=pT2)')

S = program_matrix(U, genesets())
prog = progression_score(U)
prolif, bl, caf = proliferation(S), basal_luminal(S), rank_score(U, CAF)
P = U.rank(axis=0, pct=True)
necore = P.loc[[g for g in NE_MARKERS if g in P.index]].mean()
print(f'\n[2] CÓ THÀNH PHẦN NE KHÔNG? NE lõi thứ hạng: trung vị {necore.median():.3f}, '
      f'tối đa {necore.max():.3f}, số mẫu > 0,75: {(necore > 0.75).sum()}')
print('   -> không. Đúng như kỳ vọng sinh học: UTUC gần như không chuyển dạng NE.')

NS = ['Missense_Mutation', 'Nonsense_Mutation', 'Frame_Shift_Del', 'Frame_Shift_Ins',
      'Splice_Site', 'In_Frame_Del', 'In_Frame_Ins', 'Nonstop_Mutation', 'Translation_Start_Site']
v = pd.read_csv(f'{DATA}/utuc/data_mutations.txt', sep='\t', comment='#', low_memory=False)
v = v[v.Variant_Classification.isin(NS)]
mut = {g: set(v.loc[v.Hugo_Symbol == g, 'Tumor_Sample_Barcode'].astype(str))
       for g in ['TP53', 'RB1', 'FGFR3']}
d = pd.DataFrame({'prog': prog, 'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
for g in ['TP53', 'RB1', 'FGFR3']:
    d[g.lower()] = [int(i in mut[g]) for i in d.index]
print(f'\n[3] KIỂU GEN trong {len(d)} mẫu: TP53 {d.tp53.sum()}, RB1 {d.rb1.sum()}, '
      f'FGFR3 {d.fgfr3.sum()}, TP53+RB1 {int(((d.tp53 == 1) & (d.rb1 == 1)).sum())}')
m = sm.OLS(d.prog, sm.add_constant(d[['tp53', 'prolif', 'bl']])).fit()
ci = m.conf_int().loc['tp53']
print(f'   thước đo ~ TP53 (hiệu chỉnh tăng sinh, đáy-luminal): '
      f'{m.params["tp53"]:+.2f} ({ci[0]:+.2f} đến {ci[1]:+.2f}), p {m.pvalues["tp53"]:.2g}')
m2 = sm.OLS(d.prog, sm.add_constant(d[['fgfr3', 'prolif', 'bl']])).fit()
ci2 = m2.conf_int().loc['fgfr3']
print(f'   thước đo ~ FGFR3: {m2.params["fgfr3"]:+.2f} ({ci2[0]:+.2f} đến {ci2[1]:+.2f}), '
      f'p {m2.pvalues["fgfr3"]:.2g}')
print('   RB1 chỉ 1 ca -> không chạy được neo kiểu gen đầy đủ.')

print('\n[4] ĐÍCH ADC ~ THƯỚC ĐO (hiệu chỉnh tăng sinh, đáy-luminal, CAF; n = 32)')
print(f'   {"đích":9s}{"β":>8s}{"95% CI":>22s}{"p":>9s}')
out = {}
for lab in ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3', 'MSLN', 'DCLK1', 'CDON']:
    g = first_present(U, ADC_TARGETS[lab])
    if g is None:
        continue
    y = gene_z(U, g)
    df = pd.DataFrame({'y': y, 'prog': d.prog, 'prolif': d.prolif, 'bl': d.bl, 'caf': d.caf}).dropna()
    mm = sm.OLS(df.y, sm.add_constant(df[['prog', 'prolif', 'bl', 'caf']])).fit()
    c = mm.conf_int().loc['prog']
    print(f'   {lab:9s}{mm.params["prog"]:+8.2f}   ({c[0]:+.2f} đến {c[1]:+.2f}){mm.pvalues["prog"]:9.3f}')
    out[lab] = dict(beta=round(float(mm.params['prog']), 2), lo=round(float(c[0]), 2),
                    hi=round(float(c[1]), 2), p=float(mm.pvalues['prog']))
s4 = gene_z(U, 'SRRM4')
if s4 is not None:
    print(f'   SRRM4 thứ hạng trung vị trong UTUC: {P.loc["SRRM4"].median():.3f}')

print('\n[5] SO CHÉO COHORT — thứ hạng phần trăm trung vị, cắt về tập gen chung')
dp = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
Xt = dp['tlog_sym']
Xt = Xt.rename(index={'PVRL4': 'NECTIN4'})
Xt = Xt[~Xt.index.duplicated()]
Uh = U.rename(index={'PVRL4': 'NECTIN4'})
Uh = Uh[~Uh.index.duplicated()]
common = sorted(set(Uh.index) & set(Xt.index))
print(f'   tập gen chung: {len(common)} (UTUC {Uh.shape[0]}, TCGA {Xt.shape[0]})')
Pu, Pt = Uh.loc[common].rank(axis=0, pct=True), Xt.loc[common].rank(axis=0, pct=True)
clsT = dp['t_cls']['consensusClass']
nonT = [s for s in Xt.columns if clsT.get(s) != 'NE-like']
neT = [s for s in Xt.columns if clsT.get(s) == 'NE-like']
progT = progression_score(Xt)
q = pd.qcut(progT[nonT], 5, labels=['Q1', 'Q2', 'Q3', 'Q4', 'Q5'])
print(f'   {"đích":9s}{"UTUC":>9s} | {"TCGA Q1":>9s}{"Q3":>8s}{"Q5":>8s}{"NE-like":>9s}')
for lab in ['NECTIN4', 'TROP2', 'DLL3', 'SEZ6', 'MSLN', 'DCLK1', 'CDON']:
    g = first_present(Uh, ADC_TARGETS[lab])
    g = 'NECTIN4' if lab == 'NECTIN4' and 'NECTIN4' in Pu.index else g
    if g is None or g not in Pu.index or g not in Pt.index:
        continue
    row = [float(Pt.loc[g][nonT][q == k].median()) for k in ['Q1', 'Q3', 'Q5']]
    print(f'   {lab:9s}{float(Pu.loc[g].median()):9.3f} | {row[0]:9.3f}{row[1]:8.3f}{row[2]:8.3f}'
          f'{float(Pt.loc[g][neT].median()):9.3f}')
    out.setdefault('cross', {})[lab] = dict(utuc=round(float(Pu.loc[g].median()), 3),
                                            tcga_Q1=round(row[0], 3), tcga_Q5=round(row[2], 3))
json.dump(out, open(f'{OUT}/utuc_explore.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/utuc_explore.json')
print('\nNHẮC LẠI: n = 32, 1 ca TP53+RB1, 0 ca NE. Thăm dò, không đưa vào bài.')

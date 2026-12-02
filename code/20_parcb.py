"""Bước 20 — chuỗi thời gian PARCB (GSE240057), chạy lại với signature khóa từ TCGA.

Dữ liệu: ma trận log2 upper-quartile normalised, 55 mẫu, tên cột P<người hiến>-TP<mốc>.
Số mốc khác nhau giữa người hiến (5 hoặc 6), nên vị trí được chuẩn hoá trong từng người:
  p = (i-1)/(n-1), baseline p=0, sớm 0<p<=1/3, chuyển tiếp 1/3<p<=2/3, muộn p>2/3.
Định nghĩa này phải được ghi vào bài: bản trước không nêu cách chia mốc.

Câu hỏi: thang có đi TRƯỚC danh tính thần kinh nội tiết không? Nếu dấu ấn NE đã lên
trong khi thang còn đứng yên thì thang KHÔNG phải chỉ dấu tiền-NE.
"""
import os, sys, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (DATA, OUT, ADC_TARGETS, NE_MARKERS, z, rank_score, gene_z,
                 first_present, progression_score, banner)

banner('Bước 20 — PARCB, chuỗi thời gian')
X = pd.read_csv(f'{DATA}/parcb/log2_upper.txt.gz', sep='\t', index_col=0)
X = X[~X.index.duplicated()]
X.columns = [c.strip() for c in X.columns]
print(f'{X.shape[0]} gen × {X.shape[1]} mẫu')

meta = pd.DataFrame({'sample': X.columns})
meta['donor'] = meta['sample'].str.split('-').str[0]
meta['tp'] = meta['sample'].str.extract(r'TP(\d+)').astype(int)
meta = meta.sort_values(['donor', 'tp']).reset_index(drop=True)
n_tp = meta.groupby('donor')['tp'].transform('max')
rank_tp = meta.groupby('donor')['tp'].rank(method='first')
meta['p'] = (rank_tp - 1) / (n_tp.map({k: v for k, v in zip(n_tp.index, n_tp)}) * 0 + (meta.groupby('donor')['tp'].transform('count') - 1))
meta['stage'] = pd.cut(meta.p, [-0.001, 0.0001, 1/3, 2/3, 1.001],
                       labels=['baseline', 'early', 'transitional', 'late'])
print(f"{meta.donor.nunique()} người hiến; mốc mỗi người: "
      f"{dict(meta.groupby('donor').size())}")
print('số mẫu theo giai đoạn:', dict(meta.stage.value_counts().sort_index()))

score = z(progression_score(X))
nemk = z(rank_score(X, NE_MARKERS))
meta['score'] = meta['sample'].map(score)
meta['ne'] = meta['sample'].map(nemk)

print('\n[1] TRUNG BÌNH THEO GIAI ĐOẠN (z trên 55 mẫu)')
rows = {}
for lab in ['NECTIN4', 'TROP2', 'SEZ6', 'DLL3', 'MSLN', 'DCLK1', 'CDON', 'HER2', 'STEAP1']:
    g = first_present(X, ADC_TARGETS.get(lab, [lab]))
    if g is None:
        print(f'   {lab}: không có gen'); continue
    meta[lab] = meta['sample'].map(gene_z(X, g))
    rows[lab] = meta.groupby('stage', observed=True)[lab].mean()
tbl = pd.DataFrame(rows).T
tbl.loc['thước đo (score)'] = meta.groupby('stage', observed=True)['score'].mean()
tbl.loc['dấu ấn NE'] = meta.groupby('stage', observed=True)['ne'].mean()
print(tbl.round(2).to_string())

print('\n[2] GHÉP CẶP TRONG TỪNG NGƯỜI HIẾN: baseline -> sớm')
b = meta[meta.stage == 'baseline'].set_index('donor')
e = meta[meta.stage == 'early'].groupby('donor').first()
both = sorted(set(b.index) & set(e.index))
d_ne = pd.Series({k: e.loc[k, 'ne'] - b.loc[k, 'ne'] for k in both})
d_sc = pd.Series({k: e.loc[k, 'score'] - b.loc[k, 'score'] for k in both})
print(f'   n người hiến có cả hai mốc: {len(both)}')
print(f'   dấu ấn NE tăng ở {int((d_ne > 0).sum())}/{len(both)} người, mức tăng trung bình {d_ne.mean():+.2f}')
print(f'   thước đo tăng ở {int((d_sc > 0).sum())}/{len(both)} người, mức tăng trung bình {d_sc.mean():+.2f}')
print(f"   giá trị ở mốc SỚM: dấu ấn NE {e['ne'].mean():+.2f} | thước đo {e['score'].mean():+.2f}")

print('\n[3] MỐC ĐẦU (TP1) so với MỐC CUỐI của từng người hiến')
last = meta.sort_values('tp').groupby('donor').last()
cols = ['score', 'ne', 'TROP2', 'HER2', 'STEAP1', 'MSLN', 'DCLK1', 'NECTIN4', 'SEZ6', 'DLL3']
print(f'   {"":18s}{"TP1":>8s}{"cuối":>8s}{"tăng ở":>9s}')
for c in cols:
    if c not in meta.columns and c not in ('score', 'ne'): continue
    d = last[c] - b[c]
    print(f'   {c:18s}{b[c].mean():+8.2f}{last[c].mean():+8.2f}{int((d>0).sum()):>6d}/10')

print('\n[4] AI LÊN TRƯỚC? (không phụ thuộc cách chia mốc)')
print('    Với mỗi người hiến, tìm mốc ĐẦU TIÊN mà mỗi thước đo vượt quá trung điểm')
print('    giữa giá trị TP1 và giá trị mốc cuối của CHÍNH người đó.')
rows = []
for dn, g in meta.sort_values('tp').groupby('donor'):
    g = g.reset_index(drop=True)
    r = {'donor': dn, 'n': len(g)}
    for c in ['ne', 'score']:
        v = g[c].values
        half = v[0] + (v[-1] - v[0]) / 2
        up = v[-1] > v[0]
        idx = [i for i in range(len(v)) if (v[i] >= half if up else v[i] <= half)]
        r[c] = (idx[0] / (len(v) - 1)) if idx else np.nan
    rows.append(r)
C = pd.DataFrame(rows)
C['ne_truoc'] = C['ne'] < C['score']
print(C.round(2).to_string(index=False))
print(f"\n   dấu ấn NE vượt trung điểm TRƯỚC thước đo ở {int(C.ne_truoc.sum())}/{len(C)} người hiến")
print(f"   vị trí vượt trung bình: dấu ấn NE {C['ne'].mean():.2f} | thước đo {C['score'].mean():.2f} (0 = TP1, 1 = mốc cuối)")
from scipy import stats as st
w = st.wilcoxon(C['ne'], C['score'])
print(f"   Wilcoxon ghép cặp: p = {w.pvalue:.3f}")

out = dict(stage_means=tbl.round(2).to_dict(),
           early_ne_up=int((d_ne > 0).sum()), early_score_up=int((d_sc > 0).sum()),
           n_donor=len(both), d_ne=round(float(d_ne.mean()), 2),
           d_score=round(float(d_sc.mean()), 2),
           early_ne=round(float(e['ne'].mean()), 2), early_score=round(float(e['score'].mean()), 2))
json.dump(out, open(f'{OUT}/parcb.json', 'w'), indent=1, default=str)
print(f'\n-> đã lưu {OUT}/parcb.json')

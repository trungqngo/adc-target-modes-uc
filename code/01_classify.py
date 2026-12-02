"""Bước 01 — nạp biểu hiện và gán phân nhóm đồng thuận MIBC (Kamoun 2020).

Đầu ra: out/prep.pkl  (biểu hiện log2, phân nhóm, kiểu gen TP53/RB1)
Kiểm tra nội bộ: tỷ lệ mẫu được gán nhóm, và số mẫu NE-like ở mỗi cohort.
"""
import os, sys, pickle, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import DATA, OUT, read_cbio, read_clinical, consensus_class, banner

banner('Bước 01 — phân nhóm đồng thuận')
P = {}

# ---------------- TCGA-BLCA 2017 ----------------
t_entrez, sym = read_cbio(f'{DATA}/tcga2017/data_mrna_seq_v2_rsem.txt', by='entrez')
t_cls, ngene = consensus_class(t_entrez, gene_id='entrezgene')
t_sym = t_entrez.copy()
t_sym.index = sym.reindex(t_entrez.index).values
t_sym = t_sym[~pd.isna(t_sym.index)]
t_sym = t_sym.groupby(level=0).mean()
print(f'TCGA-BLCA: {t_entrez.shape[1]} mẫu, {ngene} gen centroid khớp, '
      f'gán nhóm {t_cls.consensusClass.notna().mean()*100:.1f}%')
print(t_cls.consensusClass.value_counts().to_string())

# kiểu gen TP53/RB1 (đột biến không-im lặng HOẶC mất đoạn sâu)
mut = pd.read_csv(f'{DATA}/tcga2017/data_mutations.txt', sep='\t', comment='#', low_memory=False,
                  usecols=['Hugo_Symbol', 'Tumor_Sample_Barcode', 'Variant_Classification'])
SILENT = ['Silent', "3'UTR", "5'UTR", 'Intron', "3'Flank", "5'Flank", 'RNA', 'IGR']
mut = mut[~mut.Variant_Classification.isin(SILENT)]
mut['s'] = mut.Tumor_Sample_Barcode.str[:15]
cna = pd.read_csv(f'{DATA}/tcga2017/data_cna.txt', sep='\t').set_index('Hugo_Symbol')
cna = cna[~cna.index.duplicated()]
samples = [s for s in t_sym.columns if s in cna.columns]


def altered(g):
    m = set(mut.loc[mut.Hugo_Symbol == g, 's'])
    return pd.Series({s: int((s in m) or (cna.loc[g, s] <= -2)) for s in samples})


tp53, rb1 = altered('TP53'), altered('RB1')
print(f'TCGA: TP53 biến đổi {tp53.sum()}/{len(samples)}, RB1 {rb1.sum()}, '
      f'đồng biến đổi {int((tp53 & rb1).sum())}')

# ---------------- IMvigor210 (iAtlas harmonised) ----------------
i_sym = read_cbio(f'{DATA}/imv/data_mrna_seq_tpm.txt', by='symbol')
i_sym.columns = i_sym.columns.astype(str)
i_cls, ngene_i = consensus_class(i_sym, gene_id='hgnc_symbol')
print(f'\nIMvigor210: {i_sym.shape[1]} mẫu, {ngene_i} gen centroid khớp, '
      f'gán nhóm {i_cls.consensusClass.notna().mean()*100:.1f}%')
print(i_cls.consensusClass.value_counts().to_string())

imut = pd.read_csv(f'{DATA}/imv/data_mutations.txt', sep='\t', comment='#', low_memory=False,
                   usecols=['Hugo_Symbol', 'Tumor_Sample_Barcode', 'Variant_Classification'])
imut = imut[~imut.Variant_Classification.isin(SILENT)]
i_tp53 = pd.Series({s: int(s in set(imut.loc[imut.Hugo_Symbol == 'TP53', 'Tumor_Sample_Barcode'].astype(str)))
                    for s in i_sym.columns})
i_rb1 = pd.Series({s: int(s in set(imut.loc[imut.Hugo_Symbol == 'RB1', 'Tumor_Sample_Barcode'].astype(str)))
                   for s in i_sym.columns})
print(f'IMvigor210 (chỉ có đột biến, FoundationOne): TP53 {i_tp53.sum()}, RB1 {i_rb1.sum()}, '
      f'đồng biến đổi {int((i_tp53 & i_rb1).sum())}')

P = dict(tlog_sym=t_sym, t_entrez=t_entrez, t_cls=t_cls, tp53=tp53, rb1=rb1, t_samples=samples,
         ilog=i_sym, i_cls=i_cls, i_tp53=i_tp53, i_rb1=i_rb1)
pickle.dump(P, open(f'{OUT}/prep.pkl', 'wb'))
print(f'\n-> đã lưu {OUT}/prep.pkl')

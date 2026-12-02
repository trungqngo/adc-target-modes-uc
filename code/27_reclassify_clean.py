"""Bước 27 — phân loại LẠI, bỏ gen đích ADC khỏi centroid.

LỖI PHÁT HIỆN: centroid consensusMIBC (857 gen) CHỨA NECTIN4, TACSTD2, SEZ6 và ERBB2.
Trọng số của chúng ở lớp NE-like đúng theo hướng bài báo công bố:
  NECTIN4  NE-like -0,44  vs  luminal +1,02..+1,41
  TACSTD2  NE-like -0,18  vs  luminal +2,00..+2,57
  SEZ6     NE-like +0,87  vs  mọi lớp khác -0,49..-0,53
Nghĩa là một khối u được GÁN nhãn NE-like một phần VÌ NECTIN-4/TROP-2 thấp và
SEZ6 cao. Mọi phép so "NE-like vs không-NE" cho ba đích đó là vòng tròn: nhãn
nhóm được tạo ra từ chính biến kết cục. DLL3 KHÔNG nằm trong centroid -> sạch.

Sửa: dựng lại centroid sau khi bỏ 13 tên đích ADC, phân loại lại hai cohort,
đối chiếu nhãn, rồi chạy lại bước 26 trên nhãn sạch.
"""
import os, sys, pickle, json, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import OUT, REF, LEV, ADC_TARGETS, banner

TARGETS = {g for v in ADC_TARGETS.values() for g in v}
banner('Bước 27 — phân loại lại không dùng gen đích')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
cent = pd.read_csv(f'{REF}/centroids_consensusMIBC.csv')
cent['entrezgene'] = cent['entrezgene'].astype(str)
drop_sym = sorted(TARGETS & set(cent.hgnc_symbol.astype(str)))
drop_ez = set(cent.loc[cent.hgnc_symbol.isin(drop_sym), 'entrezgene'])
print(f'bỏ khỏi centroid {len(drop_sym)} gen: {", ".join(drop_sym)}')
print(f'centroid: {len(cent)} -> {len(cent) - len(drop_sym)} dòng')


def classify(logx, key, drop):
    c = cent[~cent[key].astype(str).isin(drop)]
    keep = [g for g in c[key].astype(str) if g in logx.index]
    cc = c.drop_duplicates(key).set_index(key).loc[keep, LEV]
    x = logx.loc[keep]
    out = {}
    for s in x.columns:
        v = x[s].values.astype(float); ok = ~np.isnan(v)
        out[s] = [np.corrcoef(v[ok], cc[l].values[ok])[0, 1] for l in LEV]
    cd = pd.DataFrame(out, index=LEV).T
    cd['corToNearest'] = cd[LEV].max(axis=1)
    cd['consensusClass'] = cd[LEV].idxmax(axis=1).where(cd['corToNearest'] >= 0.2)
    return cd, len(keep)


res = {}
for nm, logx, key, drop, old in [
        ('TCGA', d['t_entrez'], 'entrezgene', drop_ez, d['t_cls']['consensusClass']),
        ('IMvigor210', d['ilog'], 'hgnc_symbol', set(drop_sym), d['i_cls']['consensusClass'])]:
    new, ng = classify(logx, key, drop)
    o = old.copy(); o.index = o.index.astype(str)
    n = new['consensusClass'].copy(); n.index = n.index.astype(str)
    common = [s for s in n.index if s in o.index]
    chg = int((o[common] != n[common]).sum())
    ne_o = set(s for s in common if o[s] == 'NE-like')
    ne_n = set(s for s in common if n[s] == 'NE-like')
    print(f'\n{nm}: {ng} gen centroid khớp; {chg}/{len(common)} mẫu đổi nhóm '
          f'({100*chg/len(common):.1f}%)')
    print(f'  NE-like: cũ n={len(ne_o)}, mới n={len(ne_n)}, trùng {len(ne_o & ne_n)}')
    if ne_o - ne_n: print(f'    mất nhãn NE-like: {sorted(ne_o - ne_n)}')
    if ne_n - ne_o: print(f'    thêm nhãn NE-like: {sorted(ne_n - ne_o)}')
    res[nm] = dict(n_genes=ng, n_changed=chg, n_common=len(common),
                   ne_old=sorted(ne_o), ne_new=sorted(ne_n),
                   ne_overlap=len(ne_o & ne_n))
    new.to_csv(f'{OUT}/cls_clean_{nm}.csv')
json.dump(res, open(f'{OUT}/reclassify_clean.json', 'w'), indent=1)
print(f'\n-> đã lưu nhãn sạch: {OUT}/cls_clean_TCGA.csv, {OUT}/cls_clean_IMvigor210.csv')

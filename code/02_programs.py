"""Bước 02 — chấm điểm tất cả chương trình (50 Hallmark + 15 bộ tự tuyển) cho hai cohort.

Đầu ra: out/programs.pkl, out/ne_vs_rest.csv
Kiểm tra nội bộ: NE lõi phải cao rõ ở nhóm NE-like (đối chứng dương của cách chấm điểm).
"""
import os, sys, pickle, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import OUT, program_matrix, banner

banner('Bước 02 — điểm chương trình')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
R, rows = {}, []
for name, X, cls in [('TCGA', d['tlog_sym'], d['t_cls']['consensusClass']),
                     ('IMvigor210', d['ilog'], d['i_cls']['consensusClass'])]:
    cls = cls.copy()
    cls.index = cls.index.astype(str)
    X = X.copy()
    X.columns = X.columns.astype(str)
    S = program_matrix(X)
    ne = [s for s in X.columns if cls.get(s) == 'NE-like']
    rest = [s for s in X.columns if cls.get(s) != 'NE-like']
    R[name] = dict(scores=S, ne=ne, rest=rest)
    print(f'\n{name}: NE-like n={len(ne)}, còn lại n={len(rest)}')
    for p in S.index:
        v = S.loc[p]
        rows.append(dict(cohort=name, program=p,
                         diff=float(v[ne].mean() - v[rest].mean()),
                         p=float(stats.mannwhitneyu(v[ne].dropna(), v[rest].dropna()).pvalue)))
    print(f"  ĐỐI CHỨNG DƯƠNG  NE lõi: NE-like {S.loc['NE_core (CHGA/SYP/INSM1...)'][ne].mean():+.2f} "
          f"so với {S.loc['NE_core (CHGA/SYP/INSM1...)'][rest].mean():+.2f}")

T = pd.DataFrame(rows)
T['fdr'] = T.groupby('cohort')['p'].transform(lambda x: multipletests(x, method='fdr_bh')[1])
T = T.sort_values(['cohort', 'diff'], ascending=[True, False])
T.to_csv(f'{OUT}/ne_vs_rest.csv', index=False)
pickle.dump(R, open(f'{OUT}/programs.pkl', 'wb'))
print('\nTop 8 chương trình lên ở NE-like (TCGA):')
print(T[T.cohort == 'TCGA'].head(8)[['program', 'diff', 'fdr']].round(3).to_string(index=False))
print(f'\n-> đã lưu {OUT}/programs.pkl, {OUT}/ne_vs_rest.csv')

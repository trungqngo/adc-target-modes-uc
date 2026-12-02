"""Hàm dùng chung cho toàn bộ pipeline.

Mọi điểm chương trình đều chấm theo một cách duy nhất (rank-based single-sample):
  1. trong TỪNG mẫu, xếp hạng phần trăm tất cả các gen  -> loại bỏ ảnh hưởng của độ sâu đọc
  2. lấy trung bình thứ hạng của các gen trong bộ        -> điểm thô của mẫu
  3. chuẩn hoá z trong cohort                            -> so sánh được giữa các bộ gen
Cách này tương đương singscore và KHÔNG phụ thuộc vào việc cohort nào có bao nhiêu mẫu NE.
"""
import json, os, numpy as np, pandas as pd
from scipy import stats

REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ref')
DATA = os.environ.get('NEBC_DATA', os.path.expanduser('~/nebc_data'))
OUT = os.environ.get('NEBC_OUT', os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out'))
os.makedirs(OUT, exist_ok=True)

LEV = ["LumP", "LumNS", "LumU", "Stroma-rich", "Ba/Sq", "NE-like"]


# ---------------------------------------------------------------- bộ gen
def genesets():
    g = json.load(open(f'{REF}/genesets.json'))
    return {**g['HALLMARK'], **g['CURATED']}


def signature():
    """Thước đo 50 gen (25 lên + 25 xuống). Bước 03/03b dựng lại từ đầu;
    bản kèm đây để các bước sau chạy được độc lập.
    NEBC_SIG trỏ tới tệp khác -> dùng tệp đó (dùng cho thang sạch của bước 03b)."""
    return json.load(open(os.environ.get('NEBC_SIG') or f'{REF}/progression_signature_50g.json'))


NE_MARKERS = ['CHGA', 'CHGB', 'SYP', 'INSM1', 'ASCL1', 'NCAM1', 'SOX2']
NEURONAL = ['STMN2', 'SNAP25', 'SYT4', 'SCG3', 'VGF', 'SYN1', 'CELF4', 'GRIA2', 'NEFL',
            'NEFM', 'TUBB3', 'DCX', 'MAP2', 'L1CAM', 'SCN2A', 'ATP1A3', 'KCNC1']
CAF = ['COL1A1', 'COL1A2', 'COL3A1', 'COL5A1', 'COL6A3', 'FAP', 'PDGFRB', 'PDGFRA', 'DCN',
       'LUM', 'FBLN1', 'THY1', 'POSTN', 'SFRP2', 'MMP2', 'CTSK', 'COL11A1', 'VCAN']
# đích ADC: tên chuẩn + tên đồng nghĩa hay gặp trong các cohort
ADC_TARGETS = {'NECTIN4': ['NECTIN4', 'PVRL4'], 'TROP2': ['TACSTD2'], 'DLL3': ['DLL3'],
               'SEZ6': ['SEZ6'], 'MSLN': ['MSLN'], 'DCLK1': ['DCLK1'], 'CDON': ['CDON'],
               'HER2': ['ERBB2'], 'STEAP1': ['STEAP1'], 'PSMA': ['FOLH1'], 'GPC2': ['GPC2'],
               'GRPR': ['GRPR']}


# ---------------------------------------------------------------- nạp dữ liệu
def _to_log2(x, path):
    """Một số tệp của cBioPortal ĐÃ ở thang log2 (ví dụ data_mrna_seq_tpm.txt của IMvigor210,
    giá trị tối đa khoảng 22). Lấy log lần hai sẽ làm sai lệch toàn bộ điểm ở hạ nguồn, nên
    phải nhận ra. Quy tắc: nếu phân vị 99,9 dưới 30 thì coi là đã log."""
    hi = float(np.nanpercentile(x.values, 99.9))
    if hi < 30:
        print(f'  [thang] {os.path.basename(path)}: phân vị 99,9 = {hi:.1f} -> ĐÃ ở thang log2, '
              f'không log lần hai')
        return x
    print(f'  [thang] {os.path.basename(path)}: phân vị 99,9 = {hi:.0f} -> thang đếm, áp log2(x+1)')
    return np.log2(x.clip(lower=0) + 1)


def read_cbio(path, by='symbol'):
    """Đọc ma trận biểu hiện dạng cBioPortal -> log2, gen x mẫu.
    Tự nhận biết tệp đã ở thang log2 (xem _to_log2)."""
    m = pd.read_csv(path, sep='\t', low_memory=False)
    if by == 'entrez':
        m = m.dropna(subset=['Entrez_Gene_Id'])
        m['Entrez_Gene_Id'] = m['Entrez_Gene_Id'].astype(float).astype(int).astype(str)
        sym = m.groupby('Entrez_Gene_Id')['Hugo_Symbol'].first()
        x = m.drop(columns=['Hugo_Symbol']).groupby('Entrez_Gene_Id').mean(numeric_only=True)
        return _to_log2(x, path), sym
    m = m.dropna(subset=['Hugo_Symbol'])
    x = m.groupby('Hugo_Symbol').mean(numeric_only=True).drop(columns=['Entrez_Gene_Id'], errors='ignore')
    return _to_log2(x, path)


def read_clinical(path):
    return pd.read_csv(path, sep='\t', comment='#', low_memory=False)


# ---------------------------------------------------------------- chấm điểm
def z(a):
    a = pd.Series(a, dtype=float)
    s = a.std(ddof=1)
    return (a - a.mean()) / s if s and np.isfinite(s) else a * 0.0


def rank_score(X, gs):
    """Điểm chương trình theo thứ hạng trong mẫu, rồi z trong cohort."""
    P = X.rank(axis=0, pct=True)
    u = [g for g in gs if g in P.index]
    if not u:
        return None
    return z(P.loc[u].mean())


def gene_z(X, g):
    """z của một gen qua các mẫu (dùng cho chuỗi thời gian và cho hồi quy từng gen)."""
    if g not in X.index:
        return None
    v = X.loc[g]
    v = v.mean() if isinstance(v, pd.DataFrame) else v
    return z(v)


def first_present(X, names):
    for n in names:
        if n in X.index:
            return n
    return None


def program_matrix(X, sets=None):
    sets = sets or genesets()
    out = {}
    for k, v in sets.items():
        s = rank_score(X, v)
        if s is not None:
            out[k] = s
    return pd.DataFrame(out).T


def proliferation(S):
    """Trục tăng sinh = z(E2F) + z(G2M), chuẩn hoá lại."""
    return z(z(S.loc['HALLMARK_E2F_TARGETS']) + z(S.loc['HALLMARK_G2M_CHECKPOINT']))


def basal_luminal(S):
    return S.loc['Basal_squamous'] - S.loc['Urothelial_luminal']


def progression_score(X, sig=None):
    """Thước đo tiến trình chuyển dạng = trung bình thứ hạng 25 gen lên trừ 25 gen xuống."""
    sig = sig or signature()
    return z(rank_score(X, sig['up']) - rank_score(X, sig['dn']))


# ---------------------------------------------------------------- phân loại đồng thuận
def consensus_class(logx, min_cor=0.2, gene_id='entrezgene'):
    """Bản Python của consensusMIBC::getConsensusClass (Kamoun 2020).
    logx: gen x mẫu, log2; index là Entrez (str) hoặc ký hiệu HGNC."""
    cent = pd.read_csv(f'{REF}/centroids_consensusMIBC.csv')
    cent['entrezgene'] = cent['entrezgene'].astype(str)
    key = 'entrezgene' if gene_id == 'entrezgene' else 'hgnc_symbol'
    keep = [g for g in cent[key].astype(str) if g in logx.index]
    c = cent.drop_duplicates(key).set_index(key).loc[keep, LEV]
    x = logx.loc[keep]
    res = {}
    for s in x.columns:
        v = x[s].values.astype(float)
        ok = ~np.isnan(v)
        res[s] = [np.corrcoef(v[ok], c[l].values[ok])[0, 1] for l in LEV]
    cd = pd.DataFrame(res, index=LEV).T
    cd['nearest'] = cd[LEV].idxmax(axis=1)
    cd['corToNearest'] = cd[LEV].max(axis=1)
    cd['consensusClass'] = cd['nearest'].where(cd['corToNearest'] >= min_cor)
    return cd, len(keep)


# ---------------------------------------------------------------- ghép cặp theo tăng sinh
def match_by_proliferation(ne_vals, pool, k=5):
    """Mỗi khối u NE ghép với k khối u không-NE gần nhất theo điểm tăng sinh, không lặp mẫu.
    Trả về danh sách mẫu đối chứng."""
    idx, pool = [], pool.copy()
    for v in np.sort(np.asarray(ne_vals))[::-1]:        # NE cao nhất chọn trước
        o = (pool - v).abs().sort_values().index[:k]
        idx += list(o)
        pool = pool.drop(o)
    return list(dict.fromkeys(idx))


def matched_contrast(S, ne, ctl):
    """Hiệu điểm (NE - đối chứng đã ghép cặp) cho mọi chương trình, kèm Mann-Whitney."""
    rows = {}
    for p in S.index:
        v = S.loc[p]
        rows[p] = dict(diff=float(v[ne].mean() - v[ctl].mean()),
                       p=float(stats.mannwhitneyu(v[ne].dropna(), v[ctl].dropna()).pvalue))
    return pd.DataFrame(rows).T.sort_values('diff', ascending=False)


# ---------------------------------------------------------------- tiện ích
def quintiles(s, labels=('Q1', 'Q2', 'Q3', 'Q4', 'Q5')):
    return pd.qcut(s, 5, labels=list(labels))


def save(name, obj):
    p = f'{OUT}/{name}'
    if isinstance(obj, (pd.DataFrame, pd.Series)):
        obj.to_csv(p if p.endswith('.csv') else p + '.csv')
    else:
        json.dump(obj, open(p if p.endswith('.json') else p + '.json', 'w'), indent=1, default=float)
    print(f'  -> đã lưu {p}')


def banner(t):
    print('\n' + '=' * 78 + f'\n{t}\n' + '=' * 78)

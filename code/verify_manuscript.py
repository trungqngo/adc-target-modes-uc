#!/usr/bin/env python3
"""Kiểm tra mọi con số trong bản thảo với file kết quả THẬT trong out/.

Chạy:  python3 verify_manuscript.py
       python3 verify_manuscript.py --recompute     (tính lại từ prep.pkl, chậm hơn)

Nguyên tắc:
  - KHÔNG sinh dữ liệu giả, KHÔNG giá trị mặc định. Thiếu file -> SKIP, không PASS.
  - Mỗi mục ghi rõ con số bản thảo tuyên bố và đường dẫn trong file kết quả.
  - Sai số: số làm tròn 2 chữ số -> dung sai 0,005; phần trăm -> 0,05; p-value -> so bậc.
  - Thoát mã 1 nếu có FAIL, mã 0 nếu chỉ PASS/SKIP.

Dùng cho: PLOS ONE submission, bản thảo rev 364.
"""
import os, sys, json, math, argparse

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'out')
C = {'ok': '\033[32m', 'no': '\033[31m', 'sk': '\033[33m', 'z': '\033[0m'}
if not sys.stdout.isatty():
    C = {k: '' for k in C}

rows = []          # (status, claim, expected, got, where)
_cache = {}


def load(name):
    if name not in _cache:
        p = os.path.join(OUT, name)
        _cache[name] = json.load(open(p)) if os.path.exists(p) else None
    return _cache[name]


def dig(obj, path):
    """path kiểu 'TCGA/targets/NECTIN4/beta'; trả về None nếu không có."""
    cur = obj
    for k in path.split('/'):
        if cur is None:
            return None
        if isinstance(cur, list):
            try:
                cur = cur[int(k)]
            except (ValueError, IndexError):
                return None
        elif isinstance(cur, dict):
            if k not in cur:
                return None
            cur = cur[k]
        else:
            return None
    return cur


def check(claim, expected, file, path, tol=0.005, where=''):
    d = load(file)
    if d is None:
        rows.append(('SKIP', claim, expected, f'thiếu out/{file}', where))
        return
    got = dig(d, path)
    if got is None:
        rows.append(('SKIP', claim, expected, f'không có {file}:{path}', where))
        return
    if isinstance(got, (int, float)) and isinstance(expected, (int, float)):
        ok = abs(float(got) - float(expected)) <= tol
        rows.append(('PASS' if ok else 'FAIL', claim, expected,
                     round(float(got), 4), where))
    else:
        ok = str(got) == str(expected)
        rows.append(('PASS' if ok else 'FAIL', claim, expected, got, where))


def check_p(claim, max_exp, file, path, where=''):
    """p-value: chỉ cần nhỏ hơn hoặc bằng ngưỡng bản thảo nêu."""
    d = load(file)
    if d is None:
        rows.append(('SKIP', claim, f'p<={max_exp}', f'thiếu out/{file}', where))
        return
    got = dig(d, path)
    if got is None:
        rows.append(('SKIP', claim, f'p<={max_exp}', f'không có {path}', where))
        return
    rows.append(('PASS' if float(got) <= max_exp else 'FAIL', claim,
                 f'p<={max_exp}', f'{float(got):.2g}', where))


def check_len(claim, expected, file, path, where=''):
    """Kiểm ĐỘ DÀI của một danh sách, không kiểm giá trị."""
    d = load(file)
    if d is None:
        rows.append(('SKIP', claim, expected, f'thiếu out/{file}', where)); return
    got = dig(d, path)
    if not isinstance(got, list):
        rows.append(('SKIP', claim, expected, f'{path} không phải danh sách', where)); return
    rows.append(('PASS' if len(got) == expected else 'FAIL', claim,
                 expected, len(got), where))


def check_empty(claim, file, path, where=''):
    """Kiểm một nhánh RỖNG (dict/list không phần tử)."""
    d = load(file)
    if d is None:
        rows.append(('SKIP', claim, 'rỗng', f'thiếu out/{file}', where)); return
    got = dig(d, path)
    if got is None:
        rows.append(('SKIP', claim, 'rỗng', f'không có {path}', where)); return
    rows.append(('PASS' if len(got) == 0 else 'FAIL', claim, 'rỗng',
                 f'{len(got)} phần tử', where))


# ===================================================================
# ABSTRACT
# ===================================================================
S = 'Abstract'
check('cỡ mẫu dẫn xuất (n không-NE)', 398, 'signature_50g.json', 'n_non', 0.5, S)
check('n đồng biến đổi TP53+RB1 (TCGA)', 67, 'signature_50g.json', 'n_co', 0.5, S)
check('n IMvigor210 dùng được', 341, 'signature_50g.json',
      'validation/IMvigor210/n', 0.5, S)
check('n NE-like TCGA', 6, 'srrm4.json', 'TCGA/n_ne', 0.5, S)
check('n không-NE TCGA (402)', 402, 'srrm4.json', 'TCGA/n_non', 0.5, S)

for coh in ['TCGA', 'IMvigor210']:
    for tgt, b, lo, hi in [('NECTIN4', -0.34, -0.45, -0.23),
                           ('TROP2', -0.25, -0.37, -0.14),
                           ('SEZ6', 0.16, 0.07, 0.25),
                           ('DLL3', 0.05, -0.07, 0.18)]:
        if coh == 'IMvigor210':
            b, lo, hi = {'NECTIN4': (-0.39, -0.49, -0.29),
                         'TROP2': (-0.28, -0.39, -0.17),
                         'SEZ6': (0.12, 0.02, 0.21),
                         'DLL3': (0.20, 0.08, 0.31)}[tgt]
        check(f'{tgt} β ({coh})', b, 'confidence_intervals.json',
              f'{coh}/targets/{tgt}/beta', 0.005, S)
        check(f'{tgt} CI dưới ({coh})', lo, 'confidence_intervals.json',
              f'{coh}/targets/{tgt}/lo', 0.005, S)
        check(f'{tgt} CI trên ({coh})', hi, 'confidence_intervals.json',
              f'{coh}/targets/{tgt}/hi', 0.005, S)

check('UTUC NECTIN-4 β', -0.40, 'utuc_explore.json', 'NECTIN4/beta', 0.005, S)
check('UTUC NECTIN-4 CI dưới', -0.82, 'utuc_explore.json', 'NECTIN4/lo', 0.005, S)
check('UTUC NECTIN-4 CI trên', 0.03, 'utuc_explore.json', 'NECTIN4/hi', 0.005, S)
check('UTUC TROP-2 β', -0.43, 'utuc_explore.json', 'TROP2/beta', 0.005, S)
check('UTUC TROP-2 CI dưới', -0.87, 'utuc_explore.json', 'TROP2/lo', 0.005, S)
check('UTUC TROP-2 CI trên', 0.02, 'utuc_explore.json', 'TROP2/hi', 0.005, S)
check('SEZ6 ở NE-like (+5,02)', 5.02, 'tcga_locked.json',
      'per_sample/TCGA/SEZ6/mean', 0.005, S)
check('DLL3 ở NE-like (+1,78)', 1.78, 'tcga_locked.json',
      'per_sample/TCGA/DLL3/mean', 0.005, S)
check('NECTIN-4 ở NE-like (−2,82)', -2.82, 'tcga_locked.json',
      'per_sample/TCGA/NECTIN4/mean', 0.005, S)
check('TROP-2 ở NE-like (−3,23)', -3.23, 'tcga_locked.json',
      'per_sample/TCGA/TROP2/mean', 0.005, S)

# ===================================================================
# RESULTS — thang và kiểu gen
# ===================================================================
S = 'Results: thang ~ kiểu gen'
check('β kiểu gen TCGA', 1.03, 'confidence_intervals.json',
      'TCGA/score_genotype/beta', 0.005, S)
check('β kiểu gen TCGA CI trên (1,22)', 1.22, 'confidence_intervals.json',
      'TCGA/score_genotype/hi', 0.005, S)
check('β kiểu gen IMvigor', 0.76, 'confidence_intervals.json',
      'IMvigor210/score_genotype/beta', 0.005, S)
check('AUC phần dư TCGA (0,825)', 0.825, 'signature_50g.json',
      'validation/TCGA/auc_prolif', 0.0005, S)
check('AUC phần dư IMvigor (0,742)', 0.742, 'signature_50g.json',
      'validation/IMvigor210/auc_prolif', 0.0005, S)
check_len('thang 50 gen: 25 gen lên', 25, 'signature_50g.json', 'up', S)
check_len('thang 50 gen: 25 gen xuống', 25, 'signature_50g.json', 'dn', S)

# ===================================================================
# RESULTS — bậc thang đáy-luminal (S13)
# ===================================================================
S = 'Results: bậc thang đáy-luminal'
check('NECTIN-4 M2 (−0,43) TCGA', -0.43, 'bl_ladder.json', 'TCGA/NECTIN4/M2', 0.005, S)
check('NECTIN-4 M3 (−0,35) TCGA', -0.35, 'bl_ladder.json', 'TCGA/NECTIN4/M3', 0.005, S)
check('NECTIN-4 giữ 86% TCGA', 86, 'bl_ladder.json', 'TCGA/NECTIN4/keep_pct', 0.5, S)
check('NECTIN-4 giữ 105% IMvigor', 105, 'bl_ladder.json',
      'IMvigor210/NECTIN4/keep_pct', 0.5, S)
check('TROP-2 giữ 77% TCGA', 77, 'bl_ladder.json', 'TCGA/TROP2/keep_pct', 0.5, S)
check('TROP-2 giữ 99% IMvigor', 99, 'bl_ladder.json',
      'IMvigor210/TROP2/keep_pct', 0.5, S)
check('β riêng của trục đáy-luminal trên NECTIN-4 (−0,18) TCGA', -0.18,
      'bl_ladder.json', 'TCGA/NECTIN4/bl_beta', 0.005, S)

# ===================================================================
# RESULTS — đối đầu hai trục (S11)
# ===================================================================
S = 'Results: đối đầu hai trục'
check('kiểu gen trên thang A (TCGA)', 1.03, 'head_to_head.json',
      'TCGA/genotype/A một mình/beta', 0.005, S)
check('kiểu gen trên trục centroid B (TCGA)', 0.22, 'head_to_head.json',
      'TCGA/genotype/B một mình/beta', 0.005, S)
check('kiểu gen trên B: CI chứa 0 (hi=0,45)', 0.45, 'head_to_head.json',
      'TCGA/genotype/B một mình/hi', 0.005, S)
check('kiểu gen trên B (IMvigor)', 0.21, 'head_to_head.json',
      'IMvigor210/genotype/B một mình/beta', 0.005, S)
check('TROP-2 trên thang A tụt về +0,02 (TCGA)', 0.02, 'head_to_head.json',
      'TCGA/targets/TROP2/A', 0.005, S)

# ===================================================================
# RESULTS — trục centroid (S10)
# ===================================================================
S = 'Results: trục centroid'
ax = load('axis_sensitivity.json')
if ax is None:
    rows.append(('SKIP', 'NECTIN-4/TROP-2 trên trục centroid', '−0,47 / −0,55',
                 'thiếu axis_sensitivity.json', S))
else:
    want = {('TCGA', 'NECTIN4'): -0.47, ('TCGA', 'TROP2'): -0.55,
            ('IMvigor210', 'NECTIN4'): -0.45, ('IMvigor210', 'TROP2'): -0.48}
    for r in ax.get('rows', []):
        key = (r.get('cohort'), r.get('target'))
        if key in want and str(r.get('axis', '')).startswith('B '):
            exp = want.pop(key)
            got = r.get('beta')
            rows.append(('PASS' if abs(got - exp) <= 0.005 else 'FAIL',
                         f'{key[1]} trên centroid ({key[0]})', exp, got, S))
    for key, exp in want.items():
        rows.append(('SKIP', f'{key[1]} trên centroid ({key[0]})', exp,
                     'không tìm được dòng centroid', S))

# ===================================================================
# RESULTS — SRRM4 / SRRM3
# ===================================================================
S = 'Results: SRRM4'
check('SRRM4 ở NE-like TCGA (+2,77)', 2.77, 'srrm4.json',
      'TCGA/endpoint/SRRM4', 0.005, S)
check('SRRM4 ở NE-like IMvigor (+3,60)', 3.60, 'srrm4.json',
      'IMvigor210/endpoint/SRRM4', 0.005, S)
check('SRRM4 phẳng dọc thang TCGA (p=0,33)', 0.33, 'srrm4.json',
      'TCGA/gradient/SRRM4/p', 0.005, S)
check('SRRM3 ngược chiều TCGA (−0,47)', -0.47, 'srrm4.json',
      'TCGA/gradient/SRRM3/beta', 0.005, S)
check_p('SRRM3 p ≤ 3e−9 (TCGA)', 3e-9, 'srrm4.json', 'TCGA/gradient/SRRM3/p', S)
check('SCLC: SRRM3 ~ SEZ6 (+0,38)', 0.38, 'sclc_explore.json',
      'srrm3/SEZ6/beta', 0.005, S)
check('SCLC: SRRM3 ~ DLL3 (+0,24)', 0.24, 'sclc_explore.json',
      'srrm3/DLL3/beta', 0.005, S)

# ===================================================================
# RESULTS — khoảng trống (gap)
# ===================================================================
S = 'Results: khoảng trống'
check('Q5 TCGA 13,6%', 13.6, 'gap.json', 'TCGA/Q5', 0.05, S)
check('Q5 IMvigor 11,8%', 11.8, 'gap.json', 'IMvigor210/Q5', 0.05, S)
check('Q1 TCGA 1,2%', 1.2, 'gap.json', 'TCGA/Q1', 0.05, S)
check('Q1 IMvigor 0,0%', 0.0, 'gap.json', 'IMvigor210/Q1', 0.05, S)
check('toàn cohort TCGA 7,2%', 7.2, 'gap.json', 'TCGA/toan_bo', 0.05, S)
check('toàn cohort IMvigor 8,8%', 8.8, 'gap.json', 'IMvigor210/toan_bo', 0.05, S)
check('ngưỡng trung vị TCGA 6,5%', 6.5, 'gap.json',
      'TCGA/do_nhay_nguong_trung_vi_toan_bo', 0.05, S)
check('ngưỡng trung vị IMvigor 0,0%', 0.0, 'gap.json',
      'IMvigor210/do_nhay_nguong_trung_vi_toan_bo', 0.05, S)

# ===================================================================
# RESULTS — từng mẫu NE-like, loại-một
# ===================================================================
S = 'Results: từng mẫu NE-like'
check('SEZ6 loại-một thấp nhất (4,11)', 4.11, 'tcga_locked.json',
      'per_sample/TCGA/SEZ6/loo_min', 0.005, S)
check('SEZ6 loại-một cao nhất (5,82)', 5.82, 'tcga_locked.json',
      'per_sample/TCGA/SEZ6/loo_max', 0.005, S)
check('SEZ6 dương ở 6/6 u TCGA', 6, 'tcga_locked.json',
      'per_sample/TCGA/SEZ6/n_pos', 0.5, S)
check('DLL3 dương ở 4/6 u TCGA', 4, 'tcga_locked.json',
      'per_sample/TCGA/DLL3/n_pos', 0.5, S)
check('NECTIN-4 dương ở 0/6 u TCGA', 0, 'tcga_locked.json',
      'per_sample/TCGA/NECTIN4/n_pos', 0.5, S)

# ===================================================================
# RESULTS — Chen đối đầu
# ===================================================================
S = 'Results: Chen đối đầu'
check('module Chen ~ tăng sinh TCGA (+0,71)', 0.71, 'chen_headtohead.json',
      'TCGA/Chen_MEmidnightblue/rho_prolif', 0.005, S)
check('module Chen ~ tăng sinh IMvigor (+0,85)', 0.85, 'chen_headtohead.json',
      'IMvigor210/Chen_MEmidnightblue/rho_prolif', 0.005, S)
check('β kiểu gen của module Chen TCGA (+0,05)', 0.05, 'chen_headtohead.json',
      'TCGA/Chen_MEmidnightblue/beta_co', 0.005, S)
check('β kiểu gen của module Chen IMvigor (−0,13)', -0.13, 'chen_headtohead.json',
      'IMvigor210/Chen_MEmidnightblue/beta_co', 0.005, S)
check('AUC phần dư module Chen TCGA (0,513)', 0.513, 'chen_headtohead.json',
      'TCGA/Chen_MEmidnightblue/auc_resid', 0.0005, S)
check('AUC phần dư module Chen IMvigor (0,445)', 0.445, 'chen_headtohead.json',
      'IMvigor210/Chen_MEmidnightblue/auc_resid', 0.0005, S)
check('module NE đối chứng của Chen ~ tăng sinh TCGA (+0,22)', 0.22,
      'chen_headtohead.json',
      'TCGA/Chen_MEgreenyellow (đối chứng)/rho_prolif', 0.005, S)
check('kích thước module MEmidnightblue (3 354 gen)', 3354,
      'chen_headtohead.json', 'n_mid', 0.5, S)

# ===================================================================
# RESULTS — thành phần mẫu (S14, mới)
# ===================================================================
S = 'Results: thành phần mẫu'
check('proxy biểu mô dọc trục TCGA (−0,12)', -0.12, 'purity_proxy.json',
      'TCGA/specificity/EPITHELIAL proxy/0', 0.005, S)
check('proxy biểu mô dọc trục IMvigor (−0,24)', -0.24, 'purity_proxy.json',
      'IMvigor210/specificity/EPITHELIAL proxy/0', 0.005, S)
check('NECTIN-4 giữ 88% sau proxy (TCGA)', 88, 'purity_proxy.json',
      'TCGA/ladder/NECTIN4/keep_pct', 0.5, S)
check('NECTIN-4 giữ 85% sau proxy (IMvigor)', 85, 'purity_proxy.json',
      'IMvigor210/ladder/NECTIN4/keep_pct', 0.5, S)
check('TROP-2 giữ 76% sau proxy (TCGA)', 76, 'purity_proxy.json',
      'TCGA/ladder/TROP2/keep_pct', 0.5, S)
check('TROP-2 giữ 61% sau proxy (IMvigor)', 61, 'purity_proxy.json',
      'IMvigor210/ladder/TROP2/keep_pct', 0.5, S)
check('NECTIN-4 M4 (−0,30) TCGA', -0.30, 'purity_proxy.json',
      'TCGA/ladder/NECTIN4/M4', 0.005, S)
check('NECTIN-4 M4 CI dưới (−0,40) TCGA', -0.40, 'purity_proxy.json',
      'TCGA/ladder/NECTIN4/M4_lo', 0.005, S)

# biên của các chương trình ngoài biểu mô: bản thảo nói "+0,29 đến +0,56"
pp = load('purity_proxy.json')
if pp is None:
    rows.append(('SKIP', 'biên chương trình ngoài biểu mô (+0,29..+0,56)',
                 '0.29–0.56', 'thiếu purity_proxy.json', S))
else:
    vals = []
    for coh in ['TCGA', 'IMvigor210']:
        for k, v in dig(pp, f'{coh}/specificity').items():
            if 'EPITHELIAL proxy' not in k:
                vals.append(v[0])
    lo_, hi_ = min(vals), max(vals)
    ok = abs(lo_ - 0.29) <= 0.005 and abs(hi_ - 0.56) <= 0.005
    rows.append(('PASS' if ok else 'FAIL',
                 'biên chương trình ngoài biểu mô', '+0,29 .. +0,56',
                 f'{lo_:+.2f} .. {hi_:+.2f}', S))

# ===================================================================
# RESULTS — atlas 46 đích
# ===================================================================
S = 'Results: atlas 46 đích'
check('số đích có ở cả hai cohort (46)', 46, 'target_atlas.json', 'n_targets', 0.5, S)

atl = os.path.join(OUT, 'target_atlas.csv')
if not os.path.exists(atl):
    rows.append(('SKIP', 'phân loại atlas: 6 ô, 12 đích phẳng', '6 / 12',
                 'thiếu target_atlas.csv', S))
else:
    import csv
    from collections import defaultdict
    recs = list(csv.DictReader(open(atl)))
    P = defaultdict(dict)
    for r in recs:
        P[r['target']][r['cohort']] = r
    cells, flat = defaultdict(list), []
    for t, per in P.items():
        if set(per) != {'TCGA', 'IMvigor210'}:
            continue
        b = [float(per[c]['bB']) for c in ['TCGA', 'IMvigor210']]
        q = [float(per[c]['qB']) for c in ['TCGA', 'IMvigor210']]
        n = [float(per[c]['NE_like']) for c in ['TCGA', 'IMvigor210']]
        ok = all(x < 0.05 for x in q)
        ax_ = 'mòn' if ok and all(x < 0 for x in b) else \
              'tăng' if ok and all(x > 0 for x in b) else 'phẳng'
        ep = 'CAO' if all(x >= 1 for x in n) else \
             'MẤT' if all(x <= -1 for x in n) else 'không đổi'
        cells[(ax_, ep)].append(t)
        if ax_ == 'phẳng' and ep == 'không đổi':
            flat.append(t)
    rows.append(('PASS' if len(cells) == 6 else 'FAIL',
                 'atlas: số ô có đích', 6, len(cells), S))
    rows.append(('PASS' if len(flat) == 12 else 'FAIL',
                 'atlas: số đích phẳng cả hai chiều', 12, len(flat), S))
    dbl = sorted(cells.get(('mòn', 'MẤT'), []))
    want_dbl = sorted(['TROP-2', 'NECTIN-4', 'ITGB6', 'FGFR3', 'EGFR',
                       'STEAP1', 'HER2'])
    rows.append(('PASS' if dbl == want_dbl else 'FAIL',
                 'atlas: lớp mòn-và-mất ở điểm cuối', ', '.join(want_dbl),
                 ', '.join(dbl), S))

# ===================================================================
# KẾT QUẢ ÂM TÍNH (trong gói, không trong bài)
# ===================================================================
S = 'Âm tính (không đưa vào bài)'
check('OR đáp ứng atezolizumab, có hiệu chỉnh', 1.04, 'imv_response.json',
      'OR_có_hiệu_chỉnh/0', 0.005, S)
check('OR đáp ứng, CI dưới', 0.735, 'imv_response.json',
      'OR_có_hiệu_chỉnh/1', 0.005, S)
check('n đánh giá được đáp ứng', 295, 'imv_response.json', 'n', 0.5, S)
check_empty('giả thuyết tạng rỗng: không có kết quả (đã xoá khỏi bài)',
            'negative_controls.json', 'D_hollow_organ', S)

# ===================================================================
# UROMOL — nằm ở repo khác
# ===================================================================
S = 'UROMOL'
for claim, exp in [('RB1 +1,28', 1.28), ('TP53 +0,87', 0.87),
                   ('HR sau hiệu chỉnh 1,09', 1.09)]:
    rows.append(('SKIP', claim, exp,
                 'UROMOL chạy ở repo trungqngo/Uromol-data, không có trong out/',
                 S))

# ===================================================================
# TÍNH LẠI ĐỘC LẬP (tuỳ chọn)
# ===================================================================
ap = argparse.ArgumentParser()
ap.add_argument('--recompute', action='store_true',
                help='tính lại β đích và β kiểu gen từ prep.pkl')
args = ap.parse_args()

if args.recompute:
    S = 'Tính lại độc lập'
    need = [os.path.join(OUT, 'prep.pkl'), os.path.join(OUT, 'programs.pkl')]
    if not all(os.path.exists(p) for p in need):
        rows.append(('SKIP', 'tính lại từ dữ liệu thô', '—',
                     'thiếu out/prep.pkl hoặc out/programs.pkl: chạy 01 và 02 trước', S))
    else:
        import pickle, pandas as pd, statsmodels.api as sm
        sys.path.insert(0, HERE)
        from lib import (CAF, ADC_TARGETS, z, rank_score, gene_z, first_present,
                         proliferation, basal_luminal, progression_score)
        d = pickle.load(open(need[0], 'rb'))
        r = pickle.load(open(need[1], 'rb'))
        exp_t = {'TCGA': {'NECTIN4': -0.34, 'TROP2': -0.25, 'SEZ6': 0.16, 'DLL3': 0.05},
                 'IMvigor210': {'NECTIN4': -0.39, 'TROP2': -0.28, 'SEZ6': 0.12,
                                'DLL3': 0.20}}
        for name, X, cls, Sc, tp53, rb1 in [
                ('TCGA', d['tlog_sym'], d['t_cls']['consensusClass'],
                 r['TCGA']['scores'], d['tp53'], d['rb1']),
                ('IMvigor210', d['ilog'], d['i_cls']['consensusClass'],
                 r['IMvigor210']['scores'], d['i_tp53'], d['i_rb1'])]:
            X = X.copy(); X.columns = X.columns.astype(str)
            cls = cls.copy(); cls.index = cls.index.astype(str)
            Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
            non = [s for s in X.columns if cls.get(s) != 'NE-like']
            prog = progression_score(X)
            prolif, bl = proliferation(Sc)[non], basal_luminal(Sc)[non]
            caf = rank_score(X, CAF)[non]
            for lab, exp in exp_t[name].items():
                g = first_present(X, ADC_TARGETS[lab])
                y = gene_z(X, g)
                df = pd.DataFrame({'y': y[non], 'prog': prog[non], 'prolif': prolif,
                                   'bl': bl, 'caf': caf}).dropna()
                m = sm.OLS(df.y, sm.add_constant(df[['prog', 'prolif', 'bl', 'caf']])).fit()
                got = round(float(m.params['prog']), 2)
                rows.append(('PASS' if abs(got - exp) <= 0.005 else 'FAIL',
                             f'TÍNH LẠI {lab} β ({name})', exp, got, S))
            # chỉ dùng mẫu có đủ gọi đột biến, như bước 03 làm
            gn = [s for s in non if s in tp53.index and s in rb1.index]
            co = (tp53.loc[gn].astype(float).fillna(0) > 0) & \
                 (rb1.loc[gn].astype(float).fillna(0) > 0)
            dg = pd.DataFrame({'y': prog[gn], 'co': co.astype(int),
                               'prolif': prolif.reindex(gn),
                               'bl': bl.reindex(gn)}).dropna()
            mg = sm.OLS(dg.y, sm.add_constant(dg[['co', 'prolif', 'bl']])).fit()
            expg = 1.03 if name == 'TCGA' else 0.76
            gotg = round(float(mg.params['co']), 2)
            rows.append(('PASS' if abs(gotg - expg) <= 0.02 else 'FAIL',
                         f'TÍNH LẠI β kiểu gen ({name})', expg, gotg, S))

# ===================================================================
# BÁO CÁO
# ===================================================================
w = max(len(r[1]) for r in rows) + 2
sec = None
n_pass = n_fail = n_skip = 0
print()
print('=' * (w + 46))
print('KIỂM TRA SỐ LIỆU BẢN THẢO vs out/  —  dữ liệu thật, không giả lập')
print('=' * (w + 46))
for st, claim, exp, got, where in rows:
    if where != sec:
        sec = where
        print(f'\n── {sec} ' + '─' * max(0, w + 36 - len(sec)))
    col = C['ok'] if st == 'PASS' else C['no'] if st == 'FAIL' else C['sk']
    print(f'  {col}{st:4s}{C["z"]}  {claim:{w}s} bài={exp!s:>12s}  '
          f'tính={got!s:>14s}')
    n_pass += st == 'PASS'; n_fail += st == 'FAIL'; n_skip += st == 'SKIP'

print()
print('=' * (w + 46))
print(f'  {C["ok"]}PASS {n_pass}{C["z"]}   {C["no"]}FAIL {n_fail}{C["z"]}   '
      f'{C["sk"]}SKIP {n_skip}{C["z"]}   (tổng {len(rows)})')
if not args.recompute:
    print('  chạy lại với --recompute để tính lại β từ prep.pkl')
print('=' * (w + 46))
sys.exit(1 if n_fail else 0)

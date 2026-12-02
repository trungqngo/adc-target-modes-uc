"""Bước 05 — bản đồ hai nhịp đổi đích ADC (kết quả chính của bài).

Chia khối u KHÔNG-NE thành ngũ phân vị theo thước đo tiến trình, rồi xem từng đích ADC
đi thế nào; cột cuối là nhóm NE-like (mô học/phiên mã NE đã xác lập).
Hồi quy có hiệu chỉnh tăng sinh, trục đáy-luminal và CAF -> tách khỏi độ ác và mô đệm.
Hiệu chỉnh đáy-luminal là BẮT BUỘC: Yu 2026 cho thấy trục đó điều khiển NECTIN-4.

Cũng tính "khoảng trống": tỷ lệ khối u mà cả hai thế hệ đích đều dưới trung vị cohort.

Đầu ra: out/two_tempo.csv, out/gap.json, out/transition_window.json
"""
import os, sys, pickle, json, numpy as np, pandas as pd
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import (OUT, ADC_TARGETS, CAF, z, rank_score, gene_z, first_present,
                 proliferation, basal_luminal, progression_score, quintiles, banner)

banner('Bước 05 — hai nhịp đổi đích ADC')
d = pickle.load(open(f'{OUT}/prep.pkl', 'rb'))
r = pickle.load(open(f'{OUT}/programs.pkl', 'rb'))
rows, gap, win = [], {}, {}

for name, X, cls, Sc in [('TCGA', d['tlog_sym'], d['t_cls']['consensusClass'], r['TCGA']['scores']),
                         ('IMvigor210', d['ilog'], d['i_cls']['consensusClass'], r['IMvigor210']['scores'])]:
    X = X.copy(); X.columns = X.columns.astype(str)
    cls = cls.copy(); cls.index = cls.index.astype(str)
    Sc = Sc.copy(); Sc.columns = Sc.columns.astype(str)
    non = [s for s in X.columns if cls.get(s) != 'NE-like']
    ne = [s for s in X.columns if cls.get(s) == 'NE-like']
    prog = progression_score(X)
    prolif, bl, caf = proliferation(Sc)[non], basal_luminal(Sc)[non], rank_score(X, CAF)[non]
    q = quintiles(prog[non])
    print(f'\n--- {name}  (không-NE n={len(non)}, NE-like n={len(ne)})')
    print(f'{"đích":9s} {"Q1":>7s}{"Q2":>7s}{"Q3":>7s}{"Q4":>7s}{"Q5":>7s} {"NE-like":>9s}  {"beta dọc thang":>16s}')
    for lab, aliases in ADC_TARGETS.items():
        g = first_present(X, aliases)
        if g is None:
            continue
        v = gene_z(X, g)
        df = pd.DataFrame({'y': v[non], 'prog': prog[non], 'prolif': prolif, 'bl': bl, 'caf': caf}).dropna()
        m = sm.OLS(df.y, sm.add_constant(df[['prog', 'prolif', 'bl', 'caf']])).fit()
        qs = [float(v[non][q == k].mean()) for k in ['Q1', 'Q2', 'Q3', 'Q4', 'Q5']]
        nev = float(v[ne].mean()) if ne else np.nan
        print(f'{lab:9s} ' + ''.join(f'{x:+7.2f}' for x in qs) +
              f' {nev:+9.2f}  {m.params["prog"]:+8.2f} (p {m.pvalues["prog"]:.1g})')
        rows.append(dict(cohort=name, target=lab, gene=g, **{f'Q{i+1}': qs[i] for i in range(5)},
                         NE_like=nev, beta=float(m.params['prog']), p=float(m.pvalues['prog'])))

    # ---- khoảng trống: cả hai thế hệ đích đều dưới trung vị ----
    early = [first_present(X, ADC_TARGETS['NECTIN4']), first_present(X, ADC_TARGETS['TROP2'])]
    late = [first_present(X, ADC_TARGETS['DLL3']), first_present(X, ADC_TARGETS['SEZ6'])]
    early, late = [g for g in early if g], [g for g in late if g]
    # Định nghĩa: cả hai đích sớm VÀ cả hai đích muộn đều dưới MỨC TRUNG BÌNH cohort (z < 0).
    # Dùng z<0 chứ không dùng trung vị: DLL3 và SEZ6 biểu hiện rất thưa, phần lớn mẫu nằm ở
    # sàn, nên "dưới trung vị" là điều kiện không bao giờ đúng (từng cho ra 0,0% — một lỗi).
    E = pd.concat([gene_z(X, g)[non] for g in early], axis=1)
    L = pd.concat([gene_z(X, g)[non] for g in late], axis=1)
    both = ((E < 0).all(axis=1)) & ((L < 0).all(axis=1))
    alt = ((E < E.median()).all(axis=1)) & ((L < L.median()).all(axis=1))   # độ nhạy theo ngưỡng
    gap[name] = {f'Q{i+1}': float(both[q == f"Q{i+1}"].mean() * 100) for i in range(5)}
    gap[name]['toan_bo'] = float(both.mean() * 100)
    gap[name]['do_nhay_nguong_trung_vi_toan_bo'] = float(alt.mean() * 100)
    print(f'  khoảng trống (cả {"+".join(early)} và {"+".join(late)} có z < 0), % theo ngũ phân vị: ' +
          '  '.join(f'{k} {v:.1f}%' for k, v in gap[name].items() if k.startswith(("Q", "toan"))))
    print(f'  độ nhạy: nếu đổi ngưỡng sang trung vị thì còn {alt.mean()*100:.1f}% '
          f'(thấp hơn vì đích muộn biểu hiện thưa) -> con số này PHỤ THUỘC NGƯỠNG')

    # ---- cửa sổ chuyển tiếp: đích nào nhô lên ở GIỮA thang rồi tụt ----
    cand = {}
    for lab in ['MSLN', 'DCLK1', 'CDON', 'GPC2']:
        g = first_present(X, ADC_TARGETS.get(lab, [lab]))
        if g is None:
            continue
        v = gene_z(X, g)[non]
        qs = [float(v[q == f'Q{i+1}'].mean()) for i in range(5)]
        cand[lab] = dict(quintiles=qs, peak_quintile=int(np.argmax(qs)) + 1,
                         ne_like=float(gene_z(X, g)[ne].mean()) if ne else None)
    win[name] = cand
    print('  đỉnh của ứng viên cửa sổ: ' + ', '.join(f'{k} Q{v["peak_quintile"]}' for k, v in cand.items()))

pd.DataFrame(rows).to_csv(f'{OUT}/two_tempo.csv', index=False)
json.dump(gap, open(f'{OUT}/gap.json', 'w'), indent=1)
json.dump(win, open(f'{OUT}/transition_window.json', 'w'), indent=1)
print(f'\n-> đã lưu {OUT}/two_tempo.csv, gap.json, transition_window.json')
print('\nGIỚI HẠN: ngưỡng "dưới trung vị" là ngưỡng TƯƠNG ĐỐI trong cohort, không phải ngưỡng')
print('điều trị. Con số khoảng trống vì thế chỉ so sánh được trong cùng cohort.')

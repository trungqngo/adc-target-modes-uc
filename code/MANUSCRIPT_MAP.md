
| (Discussion, qualification 4) | `12_sclc_explore.py` | SRRM3 so với SRRM4 ở 81 SCLC — thăm dò, không có bảng riêng |
| (Discussion, đoạn ba tầng) | `13_range_check.py` | Biên độ thô trục đáy-luminal, ba cohort — cần `UROMOL_ROOT` trỏ tới bản chép UROMOL |
| S10 Table + Results (độ nhạy trục) | `14_axis_sensitivity.py` | Ba trục × 4 đích × 2 cohort, kèm FDR Benjamini-Hochberg |
| (Methods, Statistics) | `02_programs.py` | FDR BH cho 65 program — cột `fdr` trong `out/ne_vs_rest.csv` |
| S11 Table + Results (đối đầu hai trục) | `15_head_to_head.py` | Cả hai trục trong một mô hình, cho đích và cho kiểu gen, kèm VIF |
| S10 Table (trục EMT) + Limitations | `16_emt_check.py` | EMT so với CAF (r=0,92), EMT ở u NE, đích sau khi thêm EMT |
| Table 11 + S12 Table | `18_target_atlas.py` | Bản đồ 46 đích ADC, hai trục, hai cohort, kèm FDR |
| (Results, tiểu mục Extension) | `17_missing_targets.py` | HER2 và B7-H3 chi tiết |
| (Results, từng mẫu NE-like) + đáp phản biện | `19_tcga_locked.py` | [A] signature khóa chỉ từ TCGA, áp sang IMvigor210; [B] từng mẫu NE-like và loại-1 |

## Đổi signature (01/12/2026)
`ref/progression_signature_50g.json` giờ là bản KHÓA CHỈ TỪ TCGA. Bản cũ giữ ở
`ref/progression_signature_50g_PREVIOUS.json` để đối chiếu. Thay đổi ở `03_signature.py`:
bỏ hai điều kiện trên `lfcNE_I` (chọn gen) VÀ đổi công thức `rank` từ
`|t| * min(|lfcNE_T|, |lfcNE_I|)` sang `|t| * |lfcNE_T|`. Bỏ điều kiện mà giữ rank cũ
thì IMvigor210 vẫn tham gia xếp hạng — vòng tròn chưa xóa hết. Trùng bản cũ: 18/25 lên, 18/25 xuống.
| (Results, Objective 4 — PARCB) | `20_parcb.py` | Chuỗi thời gian GSE240057: hai tệp supplementary đặt ở `data/parcb/log2_upper.txt.gz` và `expected_counts.txt.gz`. Mốc suy từ tên cột `P<n>-TP<k>`; vị trí chuẩn hoá 0..1 trong từng người hiến. |
| S13 Table + Results (độ nhạy) | `21_bl_ladder.py` | Thang bậc hiệu chỉnh: thô -> +tăng sinh -> +đáy-luminal -> +CAF, bốn đích, hai cohort |

## Bước 22–24 (thêm 02/12/2026)

- `22_immune_axis.py` → `out/immune_axis.csv`
  65 chương trình DỌC TRỤC trong u không-NE (bài trước chỉ so ở điểm cuối).
  Miễn dịch tăng +0,20..+0,44 dọc trục, nhưng sụp −1,1..−2,0 ở NE-like.
  KHÔNG đưa vào bài như phát hiện — xem bước 24, đây là thành phần mẫu.

- `23_imv_response.py` → `out/imv_response.json`
  Thang có dự báo đáp ứng atezolizumab (IMvigor210) không? KHÔNG.
  OR/1 SD: thô 1,27 (0,95–1,70); có hiệu chỉnh 1,04 (0,73–1,47), p 0,83.
  Kết quả âm tính, giữ trong gói làm bằng chứng loại trừ.

- `24_purity_proxy.py` → `out/purity_proxy.json`  → S14 Table
  [A] Dọc trục mọi chương trình ngoài biểu mô cùng tăng (+0,29..+0,56) còn
      proxy biểu mô giảm (−0,12/−0,24) = pha loãng, không phải sinh học miễn dịch.
  [B] Thêm proxy biểu mô vào mô hình đích: NECTIN-4 giữ 88%/85%,
      TROP-2 giữ 76%/61%, SEZ6 và DLL3 gần như không đổi.
  ĐÃ đưa vào Results và mục hạn chế.

## Đã bỏ khỏi bài

- Giả thuyết tạng rỗng (dạ dày/đại trực tràng/thực quản): bước 09 mục D.
  Các cohort này là adenocarcinoma không có nhãn mô học NE, nên nhóm NE phải
  cắt ngưỡng bằng chính điểm NE lõi -> vòng tròn. `D_hollow_organ` rỗng vì
  đường dẫn file không khớp; phân tích chưa từng chạy. Đã xoá khỏi Data availability.

## verify_manuscript.py — kiểm số liệu bản thảo

    python3 verify_manuscript.py              # 110 mục, so bài với out/
    python3 verify_manuscript.py --recompute  # +10 mục, tính lại từ prep.pkl

Hiện trạng (bản thảo rev 364): **117 PASS, 0 FAIL, 3 SKIP**.

Ba SKIP là UROMOL (RB1 +1,28; TP53 +0,87; HR 1,09) — chạy ở repo
`trungqngo/Uromol-data`, không có file trong `out/`. Muốn kiểm luôn thì copy
`uromol.json` của repo đó vào `out/` rồi thêm mục vào mục UROMOL trong script.

Nguyên tắc của trình kiểm:
- Thiếu file -> SKIP, KHÔNG BAO GIỜ PASS. Không có giá trị mặc định, không giả lập.
- Dung sai: số làm tròn 2 chữ số 0,005 | phần trăm 0,05 | p-value so theo bậc.
- `--recompute` tính lại β bốn đích và β kiểu gen từ `prep.pkl` + `programs.pkl`
  (phải chạy bước 01 và 02 trước; hai file này bị loại khỏi tar cho nhẹ).
- Thoát mã 1 nếu có FAIL -> cắm được vào CI/pre-commit.

Thêm một mục mới: gọi `check(nhãn, số_bài_tuyên_bố, 'file.json', 'đường/dẫn', dung_sai, MỤC)`.
Có sẵn `check_p` (p-value), `check_len` (độ dài danh sách), `check_empty` (nhánh rỗng).

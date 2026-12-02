# Dựng lại sạch — bộ phân tích thay thế (02/12/2026)

Bản thảo cũ có ba lỗi vòng tròn xếp lồng nhau. Tất cả đã được tìm thấy, xác minh
bằng code, và sửa. Thư mục `out_clean/` là bộ kết quả mới; `out/` là bản cũ, giữ
để đối chiếu.

## Ba lỗi đã sửa

1. **Chọn gen bằng điểm cuối.** `03_signature.py` dòng 69–75 lọc và xếp hạng gen
   bằng `lfcNE_T` — log2FC ở 6 khối u NE-like, tức điểm cuối của bài. "Trục có đầu
   xa là NE-like" là hệ quả thiết kế. Sửa: `03b_signature_clean.py`, xếp hạng chỉ
   bằng `|t_co|`; thay bộ lọc nhiễu `|lfcNE_T|≥0,5` bằng `|beta_co|≥0,5` (cùng độ
   lớn, đo trên NHÃN thay vì điểm cuối) + ngưỡng biểu hiện + bỏ locus chưa chú giải.
   Chỉ 8/50 gen trùng danh sách cũ.

2. **Hiệu basal−luminal.** Bản cũ hiệu chỉnh `Basal_squamous − Urothelial_luminal`,
   buộc hai nửa chung một hệ số, nên không hút được phương sai luminal. Mọi mô hình
   mới tách thành hai hiệp biến riêng.

3. **Centroid phân loại chứa gen đích.** Centroid consensusMIBC (857 gen) chứa 13
   gen trong bảng đích ADC, gồm NECTIN4, TACSTD2, SEZ6, NCAM1 (CD56), ERBB2. Khối u
   được GÁN nhãn NE-like một phần VÌ các gen đó. Sửa: `27_reclassify_clean.py` và
   `32_atlas_clean.py` dựng centroid 844 gen đã bỏ cả 13, dùng cho CẢ nhãn VÀ trục
   kiểu hình. Nhãn NE-like không đổi (vẫn 6 khối u mỗi cohort) — nhưng giờ đã chứng
   minh được là độc lập với điểm cuối.

## Thang mới (03b)

| kiểm tra | kết quả |
|---|---|
| AUC ngoài mẫu, nested CV (chọn gen TRONG fold) | 0,802 ± 0,054 |
| quét k = 10/25/50/100 | 0,795 / 0,802 / 0,796 / 0,785 (phẳng) |
| β kiểu gen TCGA (trong mẫu) | +1,36 (+1,17, +1,55) |
| β kiểu gen IMvigor210 (ngoài cohort) | +0,99 (+0,64, +1,33) |
| ổn định danh sách gen (200 bootstrap) | trung vị 0,34 |
| ổn định THANG (60 bootstrap) | r 0,925 (0,77–0,97) |
| tương quan với luminal | −0,44 / −0,24 (cũ −0,57) |
| vị trí NE-like (ngoài mẫu) | phân vị 0,80 / 0,84 |
| cùng chiều NE-like | 35/50 gen, p 0,01 (cũ: ép 50/50) |

## Các bước mới

| bước | nội dung | đầu ra |
|---|---|---|
| 03b | chọn gen sạch, nested CV, bootstrap | signature_clean.json |
| 25 | đích ADC trên thang mới, luminal riêng | targets_clean.json |
| 26 | bước nhảy NE-like, ghép cặp theo điểm thang | discontinuity.json |
| 27 | phân loại lại không dùng gen đích | cls_clean_*.csv |
| 28 | phân rã trung gian, phơi nhiễm = kiểu gen DNA | mediation.json |
| 30 | PARCB: kiểu gen cố định, kiểu hình đến sau | parcb_clean.json |
| 31 | trục kiểu gen vs trục kiểu hình | axis_contrast.csv |
| 32 | bảng 46 đích, centroid không chứa đích | atlas_clean.csv |
| 33 | UROMOL (NMIBC, n=371) | uromol_clean.json |

Chạy lại: `NEBC_SIG=ref/axis_clean_50g.json NEBC_OUT=out_clean NEBC_DATA=<đường dẫn> python3 <bước>.py`

## Lực thống kê thật của từng cohort (cho câu hỏi kiểu gen)

| cohort | n | đồng biến đổi | kiểu gen gọi bằng | cỡ tác động nhỏ nhất phát hiện được |
|---|---|---|---|---|
| TCGA-BLCA | 398 | 67 | đột biến + mất đoạn sâu | 0,38 SD |
| IMvigor210 | 341 | 25 | chỉ đột biến (panel) | 0,58 SD |
| UROMOL (NMIBC) | 371 | 12 | chỉ đột biến | 0,82 SD |
| UTUC | 32 | **1** | chỉ đột biến | không dùng được |

Null kiểu gen thực chất dựa vào TCGA một mình. Phải ghi trong Limitations.

## Hai câu trong bản thảo cũ KHÔNG nói được nữa

- "present in upper tract tumours, where neuroendocrine transformation essentially
  never occurs" — UTUC có 32 mẫu, 1 ca đồng biến đổi.
- "The decline was absent in non-muscle-invasive disease" — ở UROMOL, NECTIN-4
  GIẢM theo trục (−0,173, p 0,0008). Ngược chiều câu đã viết.

# Bộ mã tái lập — hai nhịp đổi đích ADC trong chuyển dạng thần kinh nội tiết ở ung thư bàng quang

Toàn bộ kết quả trong bài được sinh ra từ chín script trong thư mục này. Chỉ dùng dữ liệu mở.
Viết bằng Python, không cần R.

## Chạy

### Chỉ kiểm số liệu bản thảo (nhanh, KHÔNG cần tải dữ liệu)

`out/` đã có sẵn trong gói, nên kiểm được ngay. Tầng này chỉ dùng thư viện chuẩn
của Python, không cần `pip install` gì:

```bash
python3 verify_manuscript.py
```

### Chạy lại toàn bộ

```bash
pip install -r requirements.txt
export NEBC_DATA=$HOME/nebc_data      # nơi lưu dữ liệu tải về (~1,1 GB)
bash run_all.sh
python3 verify_manuscript.py --recompute
```

Chạy lại một bước: `python3 05_two_tempo.py`.
Từ bước 5 trở đi: `bash run_all.sh 05`. Chỉ bước 22–24: `bash run_all.sh 22 24`.
Thời gian chạy hết khoảng 25–40 phút, phần lớn là bước 02 (chấm 65 bộ gen cho 755 mẫu).

Hai nguồn KHÔNG tự tải được:
- **GSE240057 (PARCB, bước 20)**: tải tay hai tệp supplementary từ GEO, đặt vào
  `$NEBC_DATA/parcb/log2_upper.txt.gz` và `expected_counts.txt.gz`.
- **UROMOL (bước 13 và các số NMIBC)**: chạy ở repo `trungqngo/Uromol-data`;
  `verify_manuscript.py` báo SKIP cho ba số đó.

## Thứ tự các bước

| Bước | Tệp | Làm gì | Đầu ra |
|---|---|---|---|
| 00 | `00_download_data.py` | Tải 7 cohort từ cBioPortal datahub | `$NEBC_DATA/` |
| 01 | `01_classify.py` | Phân nhóm đồng thuận MIBC + kiểu gen TP53/RB1 | `prep.pkl` |
| 02 | `02_programs.py` | Chấm điểm 65 chương trình cho hai cohort | `programs.pkl`, `ne_vs_rest.csv` |
| 03 | `03_signature.py` | Dựng lại thước đo tiến trình 50 gen + kiểm chứng | `signature_50g.json` |
| 04 | `04_chen_headtohead.py` | Đối đầu với module NE-like của Chen 2026 | `chen_headtohead.json` |
| 05 | `05_two_tempo.py` | **Kết quả chính**: bản đồ hai nhịp đổi đích + khoảng trống | `two_tempo.csv`, `gap.json` |
| 06 | `06_cross_organ.py` | Kiểm chứng ở tuyến tiền liệt (SU2C, Beltran) | `cross_organ.csv` |
| 07 | `07_matched_lineage.py` | Dòng tế bào so với độ ác, ghép cặp theo tăng sinh | `matched_lineage.csv` |
| 08 | `08_srrm4.py` | SRRM4 — công tắc của nhịp thứ hai | `srrm4.json` |
| 09 | `09_negative_controls.py` | Các kết quả âm tính và đối chứng vòng tròn | `negative_controls.json` |

`lib.py` chứa mọi hàm dùng chung: cách chấm điểm, phân loại đồng thuận, ghép cặp theo tăng sinh.
Đọc nó trước nếu muốn hiểu phương pháp.

## Dữ liệu

Tự tải được từ cBioPortal datahub (bước 00):

| Thư mục | Study | Dùng để |
|---|---|---|
| `tcga2017/` | `blca_tcga_pub_2017` | cohort khám phá (408 mẫu, u nguyên phát chưa điều trị) |
| `imv/` | `blca_iatlas_imvigor210_2017` | cohort kiểm chứng (347 mẫu, sau platinum) |
| `su2c/` | `prad_su2c_2019` | kiểm chứng chéo cơ quan (266 mẫu, 22 NE mô học) |
| `nepc/` | `nepc_wcm_2016` | kiểm chứng chéo cơ quan (49 mẫu, 15 NE mô học) |
| `gi/stad`, `gi/coadread`, `gi/esca` | `*_tcga_pan_can_atlas_2018` | đối chứng âm tạng rỗng |

**Hai nguồn phải lấy tay:**

1. **Chen 2026 Table S1** (`mmc2.xlsx`) từ trang bài báo trên *Cell Reports Medicine*.
   Bản đã phân tích sẵn có trong `ref/chen2026_modules.json`, nên bước 04 chạy được ngay.
2. **GSE240057** (chuỗi thời gian PARCB, Chen CC và cs., *Cancer Cell* 2023) từ GEO.
   Đặt vào `$NEBC_DATA/parcb/`. Không có thì bước 06 bỏ qua phần thời gian và in lại
   các số đã công bố để đối chiếu.

## Tệp kèm trong `ref/`

| Tệp | Nội dung |
|---|---|
| `centroids_consensusMIBC.csv` | Centroid của 6 phân nhóm, lấy từ gói R `consensusMIBC` (Kamoun 2020) |
| `genesets.json` | 50 bộ Hallmark (MSigDB 7.5.1) + 15 bộ tự tuyển, đúng như đã dùng |
| `chen2026_modules.json` | Các module WGCNA của Chen 2026, phân tích từ Table S1 |
| `progression_signature_50g.json` | Thước đo 50 gen đã chốt |

Các bước 04–09 dùng thước đo đã chốt trong `ref/`, không dùng bản mà bước 03 dựng lại.
Lý do: kết quả không đổi theo phiên bản thư viện. Bước 03 tự in ra mức trùng khớp giữa hai
bản — phải là 25/25 và 25/25. Nếu lệch, dữ liệu hoặc phiên bản đã khác.

## Những cái bẫy đã gặp, đã xử lý trong mã

Ghi lại để người chạy lại không mắc lại:

1. **Tệp TPM của IMvigor210 ĐÃ ở thang log2** (phân vị 99,9 khoảng 15,7). Lấy log lần hai
   làm sai lệch toàn bộ điểm ở hạ nguồn. `lib._to_log2` tự nhận biết và in ra quyết định —
   đọc dòng `[thang]` ở mỗi lần nạp dữ liệu để kiểm tra.
2. **Lọc gen biểu hiện thấp là bắt buộc** khi tính log2FC cho nhóm NE-like. Không lọc thì
   lincRNA và pseudogene nhiễu lọt vào top-25 và danh sách 50 gen không tái lập được.
3. **Ngưỡng "dưới trung vị" không dùng được cho DLL3 và SEZ6**: hai gen này biểu hiện rất
   thưa, phần lớn mẫu ở sàn, nên điều kiện đó cho ra 0,0% một cách giả tạo. Bước 05 dùng
   z < 0 (dưới mức trung bình cohort) và in kèm độ nhạy theo ngưỡng.
4. **Top-315 theo module membership phải dựng ở cohort này và áp vào cohort kia.** Dựng và
   thử cùng một cohort cho kết quả sai lệch vì PC1 có thể đổi dấu.
5. **Nhãn mô học NE nằm ở cột khác nhau giữa hai cohort tuyến tiền liệt**: SU2C dùng
   `PATHOLOGY_CLASSIFICATION`, Beltran dùng `CANCER_TYPE_DETAILED` (cột
   `PATHOLOGY_CLASSIFICATION` của Beltran chỉ là mã A–E).
6. **Beltran chỉ có 34 mẫu không-NE**, nên phần ngũ phân vị của cohort đó không đủ lực.
   Chỉ dùng cột "NE mô học". Bước 06 tự in cảnh báo.

## Quy tắc chống vòng tròn

Ba lần trong quá trình làm, một "phát hiện" hoá ra là bộ gen tự đo lại chính nhóm mẫu đã
dùng để định nghĩa nó (trục REST, giả thuyết tạng rỗng, giả thuyết cơ học). Bước 09 ghi lại
cả ba kèm số.

**Trước khi chạy bất kỳ bộ gen mới nào, kiểm tra chồng lấp với bộ NE lõi và với danh sách
`NEURONAL` trong `lib.py`.** Nhóm mẫu không bao giờ được định nghĩa bằng cùng thứ sẽ đem đi
kiểm định.

## Giấy phép dữ liệu

TCGA, SU2C, Beltran và các cohort PanCancer Atlas là dữ liệu mở qua cBioPortal. IMvigor210 là
bản hài hoà của iAtlas. Trích dẫn bài gốc của từng cohort khi dùng.

"""Bước 00 — tải toàn bộ dữ liệu từ cBioPortal datahub (dữ liệu mở, không cần đăng nhập).

Chạy:  python3 00_download_data.py
Đặt nơi lưu bằng biến môi trường NEBC_DATA (mặc định ~/nebc_data).
Tổng dung lượng sau khi giải nén khoảng 1,1 GB.
"""
import os, sys, subprocess, tarfile, shutil
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib import DATA, banner

BASE = 'https://media.githubusercontent.com/media/cBioPortal/datahub/master/public'

# thư mục đích -> (tên study trên datahub, các tệp cần)
STUDIES = {
    'tcga2017': ('blca_tcga_pub_2017', ['data_mrna_seq_v2_rsem.txt', 'data_mutations.txt',
                                        'data_cna.txt', 'data_clinical_sample.txt',
                                        'data_clinical_patient.txt']),
    'imv':      ('blca_iatlas_imvigor210_2017',    ['data_mrna_seq_tpm.txt', 'data_mutations.txt',
                                        'data_clinical_sample.txt', 'data_clinical_patient.txt']),
    'su2c':     ('prad_su2c_2019',     ['data_mrna_seq_fpkm_polya.txt', 'data_mutations.txt',
                                        'data_clinical_sample.txt', 'data_clinical_patient.txt']),
    'nepc':     ('nepc_wcm_2016',      ['data_mrna_seq_fpkm.txt', 'data_clinical_sample.txt',
                                        'data_clinical_patient.txt']),
    # cùng dòng tế bào, khác vị trí: ung thư biểu mô niệu đường trên
    'utuc':     ('utuc_cornell_baylor_mdacc_2019', ['data_mrna_seq_rpkm.txt', 'data_mutations.txt',
                                                    'data_clinical_sample.txt']),
    # mô NE kinh điển, chỉ dùng để kiểm tra SRRM3 so với SRRM4 (bước 12, thăm dò)
    'lung':     ('sclc_ucologne_2015', ['data_mrna_seq_fpkm.txt', 'data_clinical_sample.txt']),
    # đối chứng âm: ung thư tạng rỗng đường tiêu hoá
    'gi/stad':     ('stad_tcga_pan_can_atlas_2018', ['data_mrna_seq_v2_rsem.txt', 'data_clinical_sample.txt']),
    'gi/coadread': ('coadread_tcga_pan_can_atlas_2018', ['data_mrna_seq_v2_rsem.txt', 'data_clinical_sample.txt']),
    'gi/esca':     ('esca_tcga_pan_can_atlas_2018', ['data_mrna_seq_v2_rsem.txt', 'data_clinical_sample.txt']),
}


def fetch(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 10_000:
        print(f'  đã có: {os.path.basename(dest)}')
        return True
    print(f'  tải: {url}')
    r = subprocess.run(['curl', '-fsSL', '--retry', '3', '-o', dest, url])
    if r.returncode != 0 or not os.path.exists(dest) or os.path.getsize(dest) < 10_000:
        if os.path.exists(dest):
            os.remove(dest)
        print(f'  THẤT BẠI: {url}')
        return False
    return True


banner('Bước 00 — tải dữ liệu')
print(f'Nơi lưu: {DATA}')
missing = []
for sub, (study, files) in STUDIES.items():
    d = os.path.join(DATA, sub)
    os.makedirs(d, exist_ok=True)
    print(f'\n[{sub}]  study = {study}')
    for f in files:
        if not fetch(f'{BASE}/{study}/{f}', os.path.join(d, f)):
            missing.append(f'{study}/{f}')

print('\n' + '-' * 78)
if missing:
    print('Các tệp KHÔNG tải được (datahub có thể đã đổi tên tệp):')
    for m in missing:
        print('  ', m)
    print('\nCách xử lý: mở https://www.cbioportal.org/datasets, tải study tương ứng,')
    print(f'giải nén và đặt các tệp vào đúng thư mục con trong {DATA}.')
    sys.exit(1)
print('Xong. Tất cả tệp đã sẵn sàng.')
print('\nHai nguồn KHÔNG tự tải được, phải lấy tay (xem README):')
print('  - Chen 2026 Table S1 (mmc2.xlsx) từ trang bài báo  -> ref/chen2026_modules.json đã kèm bản đã phân tích')
print('  - GSE240057 (chuỗi thời gian PARCB) từ GEO          -> đặt hai tệp supplementary vào')
print("    data/parcb/log2_upper.txt.gz và data/parcb/expected_counts.txt.gz; bước 20 dùng tệp log2.")

#!/usr/bin/env bash
# Chạy toàn bộ pipeline. Mỗi bước ghi kết quả vào out/ và in ra màn hình.
# Dùng:  bash run_all.sh            (tải dữ liệu nếu chưa có, rồi chạy hết 00..24)
#        bash run_all.sh 05         (chỉ chạy từ bước 05 trở đi)
#        bash run_all.sh 22 24      (chỉ chạy bước 22 đến 24)
#
# SỬA 02/12/2026: bản trước dùng `for f in 0*.py` nên CHỈ chạy bước 00–09;
# mười lăm bước 10–24 bị bỏ im lặng. So sánh `<` cũng là so chuỗi nên "10" < "05".
# Nay quét [0-9][0-9]_*.py và so sánh bằng số.
set -euo pipefail
cd "$(dirname "$0")"
export NEBC_DATA="${NEBC_DATA:-$HOME/nebc_data}"
export NEBC_OUT="${NEBC_OUT:-$PWD/out}"
mkdir -p "$NEBC_OUT" logs

FROM=$((10#${1:-0}))
TO=$((10#${2:-99}))

echo "Dữ liệu: $NEBC_DATA"
echo "Kết quả: $NEBC_OUT"
echo "Chạy bước $(printf '%02d' "$FROM") đến $(printf '%02d' "$TO")"

ran=0
for f in $(ls [0-9][0-9]_*.py | sort); do
  n=$((10#${f%%_*}))
  if (( n < FROM || n > TO )); then
    echo "bỏ qua $f"
    continue
  fi
  echo
  echo "################ $f ################"
  python3 "$f" 2>&1 | tee "logs/${f%.py}.log"
  ran=$((ran+1))
done

echo
echo "Đã chạy $ran bước. Nhật ký trong logs/, kết quả trong $NEBC_OUT"
echo
echo "Kiểm số liệu bản thảo:"
echo "  python3 verify_manuscript.py --recompute"

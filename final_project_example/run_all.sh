#!/bin/bash
# 입문판 교재의 모든 실행 기록(outputs/*.txt)을 다시 만든다. 실행 위치: code/
set -e
export PYTHONPATH=.
for s in s01 s02a s02b s02c s02d s02e s02f s03a s03b s03c \
         s04a s04b s04c s04d s05a s05b s05c s06a s06b \
         s07a s07b s07c s07d s08a s08b s08c s09a s09b s09c \
         s10a s10b b1 b2 b3 b4 run s12a s12b s12c my_accident; do
  echo "$s"
  python3 $s.py > outputs/$s.txt
done
for d in sfr30 my_tau20 my_n10; do
  python3 my_case.py $d.inp ulof > outputs/case_${d}_ulof.txt
done
echo "done"

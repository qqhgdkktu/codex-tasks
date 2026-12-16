set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
clang++ -O3 -std=c++17 -dynamiclib gram.cpp -o gram.so
python3 -B -u corner.py
python3 -B -u cover.py
python3 -B -u cross.py

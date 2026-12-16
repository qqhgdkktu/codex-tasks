set -eu
export VECLIB_MAXIMUM_THREADS=1
clang++ -O3 -std=c++17 -ffp-contract=off chamber.cpp -framework Accelerate -o chamber
./chamber

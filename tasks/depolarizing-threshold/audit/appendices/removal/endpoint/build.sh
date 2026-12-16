set -eu
clang++ -O3 -Wno-deprecated-declarations -std=c++17 -ffp-contract=off -fno-math-errno -framework Accelerate cover.cpp -o cover

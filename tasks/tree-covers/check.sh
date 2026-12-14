#!/bin/sh
# Reproduce the checks locally. Keep C++ and Python assertions enabled.
set -eu
cd "$(dirname "$0")"
mkdir -p build
run_python() {
    python3 -B proof/ru/verify.py > build/verify.log
    python3 -B proof/ru/audit.py > build/audit.log
    cat build/verify.log build/audit.log
    python3 -B checks/terminal.py
    python3 -B checks/compare.py
}
run_lean() {
    (
        cd lean
        lean --version
        for file in Upper Geometry Counting Trace Terminal; do
            log="../build/$file.log"
            if ! lean -j1 -DwarningAsError=true "$file.lean" > "$log" 2>&1; then
                cat "$log"
                exit 1
            fi
            cat "$log"
            grep -q 'axioms' "$log"
            if grep -Eq 'sorryAx|ofReduceBool|ofReduceNat' "$log"; then exit 1; fi
        done
    )
}
compile() {
    "${CXX:-c++}" -std=c++20 -O3 -Wall -Wextra -Wpedantic "$@"
}
run_search() {
    compile search/cover8.cpp -o build/cover8
    build/cover8 > build/eight.log
    cat build/eight.log
    grep -Fq '141988 searched, 7555041 fixed pairs tried' build/eight.log
    build/cover8 --expanded > build/expanded.log
    cat build/expanded.log
    grep -Fq '2535754 searched, 115519425 fixed pairs tried' build/expanded.log
    compile search/nine.cpp -o build/nine
    compile -DMST_ONLY search/nine.cpp -o build/nine-mst
    compile checks/independent.cpp -o build/independent
    build/nine > build/nine.log
    tail -n 2 build/nine.log
    build/nine-mst > build/nine-mst.log
    cmp build/nine.log build/nine-mst.log
    grep -Fq 'not excluded: 2468 2299018 62467198 15496670 8 8 0' build/nine.log
    grep '^certificate ' build/nine.log > build/checked.txt
    cmp build/checked.txt checks/terminal.txt
    build/independent checks/terminal.txt > build/independent.log
    tail -n 3 build/independent.log
    python3 -B checks/terminal.py
}
case "${1:-all}" in
    python) run_python ;;
    lean) run_lean ;;
    search) run_search ;;
    all) run_python; run_lean; run_search ;;
    *) echo "Usage: sh check.sh [python|lean|search|all]" >&2; exit 2 ;;
esac
echo "Requested checks completed."

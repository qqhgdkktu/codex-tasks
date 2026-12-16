#!/bin/sh
# Usage: sh verify.sh [quick|norms|models|rebuild|full]
set -eu
cd "$(dirname "$0")"
home=$PWD
py=${SAGE_PYTHON:-python3}
lean=${LEAN:-lean}
jobs=${WORKERS:-2}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset CHECK_BASE PYTHONOPTIMIZE
tmp=$(mktemp -d "${TMPDIR:-/tmp}/s3457-512.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
run() {
    log=$1
    shift
    printf '%s\n' "Checking $log"
    "$@" > "$tmp/$log"
    cmp "$log" "$tmp/$log"
}
quick() {
    run glue.log "$py" -B glue.py
    run quick.log "$py" -B audit.py --quick
    run combined.log "$py" -B combined.py
    run lean.log "$lean" -j1 Separators.lean
    run combined-lean.log "$lean" -j1 Combined.lean
}
norms() {
    run extended.log "$py" -B extend.py --workers "$jobs"
    run audit.log "$py" -B audit.py
    run conjugates.log "$py" -B conjugates.py
}
models() {
    run completions.log "$py" -B completions.py
    run completions.log "$py" -B completions.py 81
    run simple.log "$py" -B simple.py
    run oldcheck.log "$py" -B modelcheck.py 0 1
    run transport.log "$py" -B transport.py --workers "$jobs"
}
rebuild() {
    (
        cd "$tmp"
        "$py" -B "$home/scan.py" > scan.log
        cmp places.json "$home/places.json"
        "$py" -B "$home/prescribe.py"
        "$py" -B "$home/realplace.py"
        "$py" -B "$home/batch.py" --workers "$jobs" > rebuild.log
        "$py" -B "$home/compare.py"
    )
}
case "${1:-quick}" in
    quick) quick ;;
    norms) norms ;;
    models) models ;;
    rebuild) rebuild ;;
    full) quick; norms; models; rebuild ;;
    *) echo 'Use quick, norms, models, rebuild or full.' >&2; exit 2 ;;
esac
echo 'All selected calculations agree.'

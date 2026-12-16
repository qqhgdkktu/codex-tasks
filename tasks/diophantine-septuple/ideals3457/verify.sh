#!/bin/sh
# Usage: sh verify.sh [quick|arithmetic|octic|higher|transport|full]
set -eu
cd "$(dirname "$0")"
py=${SAGE_PYTHON:-python3}
lean=${LEAN:-lean}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE CHECK_BASE
tmp=$(mktemp -d "${TMPDIR:-/tmp}/s3457-ideal.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
run() {
    log=$1
    shift
    name=$(basename "$log")
    printf '%s\n' "Checking $name"
    "$@" > "$tmp/$name"
    cmp "$log" "$tmp/$name"
}
quick() {
    run comparison.log "$py" -B compare.py
    run octic.log "$py" -B octic.py
    run obstruction.log "$py" -B obstruction.py
}
arithmetic() {
    run descent.log "$py" -B descent.py
    run lean.log "$lean" -j1 Cups.lean
    run verify.log "$py" -B verify.py
    run both.log "$py" -B both.py
    run independence.log "$py" -B independence.py
    run recheck.log "$py" -B recheck.py
    run masks.log "$lean" -j1 Masks.lean
    run controls.log "$py" -B controls.py
}
octic() {
    run corrected.log "$py" -B corrected.py
    run targets.log "$py" -B next_step.py
}
higher() {
    run verify.log "$py" -B verify.py 83
    run corrected.log "$py" -B corrected.py 83
}
transport() {
    run ../upper3457/transport.log "$py" -B ../upper3457/transport.py --workers "${WORKERS:-1}"
}
case "${1:-quick}" in
    quick) quick ;;
    arithmetic) arithmetic ;;
    octic) octic ;;
    higher) higher ;;
    transport) transport ;;
    full) quick; arithmetic; octic; higher; transport ;;
    *) echo "Use quick, arithmetic, octic, higher, transport or full" >&2; exit 2 ;;
esac
echo "All requested checks passed."

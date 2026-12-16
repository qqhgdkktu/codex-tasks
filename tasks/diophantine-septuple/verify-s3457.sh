#!/bin/sh
# Replay the three papers of 16 December, including the two explicit lifts.
set -eu
cd "$(dirname "$0")"
mode=${1:-quick}
case "$mode" in
    quick|full) ;;
    *) echo "Usage: sh verify-s3457.sh [quick|full]" >&2; exit 2 ;;
esac
unset T PYTHONPATH PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d "${TMPDIR:-/tmp}/s3457-papers.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
replay() {
    expected=$1
    shift
    echo "Checking $expected"
    "${PYTHON:-python3}" -B "$@" > "$tmp/output"
    cmp "$expected" "$tmp/output"
}
sh quadratic3457/verify.sh "$mode"
sh ideals3457/verify.sh "$mode"
(cd ray3457 && replay raycheck.log raycheck.py ..)
cd lift00
replay replay.log run.py
replay crt.log combine.py --build
replay ideal_identity.log ideal_identity.py
echo "All three papers: $mode checks passed."

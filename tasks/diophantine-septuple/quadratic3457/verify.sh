#!/bin/sh
# Use a Python executable with SageMath installed for the two optional Sage checks.
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH
py=${PYTHON:-python3}
sp=${SAGE_PYTHON:-python3}
lean=${LEAN:-lean}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/s3457-quadratic.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
run_check() {
    report=$1
    shift
    printf '%s\n' "Recomputing $report"
    mkdir -p "$tmp/$(dirname "$report")"
    "$@" > "$tmp/$report"
    cmp "$report" "$tmp/$report"
}
basic_checks() {
    run_check verification.log "$py" -B check.py
    run_check jets83.log "$py" -B jets83.py . S3457.csv
    for i in 3 7 9 11; do
        run_check v"$i"/check.log "$py" -B orbit_check.py "$i"
    done
    run_check comparison/check.log "$py" -B matches.py
    run_check conclusions.log "$py" -B conclusions.py
}
independent_checks() {
    run_check sage_sieve.log "$sp" -B sage_sieve.py
    run_check mumford_check.log "$sp" -B mumford_check.py
    for i in 3 7 9 11; do
        run_check v"$i"/sage_sieve.log "$sp" -B sage_sieve.py v"$i"
        run_check v"$i"/mumford_check.log "$sp" -B mumford_check.py v"$i"
    done
}
case "${1:-quick}" in
    quick) basic_checks ;;
    sage) independent_checks ;;
    full)
        basic_checks
        independent_checks
        run_check primes.log "$py" -B slopes.py --repeat
        run_check lean.log "$lean" -j1 Slope.lean
        run_check orbit_lean.log "$lean" -j1 OrbitSlope.lean
        ;;
    *) echo "Use quick, sage or full" >&2; exit 2 ;;
esac
echo "All requested transcripts match."

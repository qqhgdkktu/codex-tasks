#!/bin/sh
# Mikita Aharodni, 13 December 2026. Run from a fresh extraction.
set -eu
cd "$(dirname "$0")"
root=$PWD
out=${1:-"$root/run"}
mkdir -p "$out"
out=$(cd "$out" && pwd)
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
sagerun() {
    if [ -n "${SAGE_PYTHON:-}" ]; then
        "$SAGE_PYTHON" "$@"
    else
        sage -python "$@"
    fi
}
(
    cd elliptic
    python3 verify.py > "$out/height.log"
    python3 verify_uniform.py > "$out/uniform.log"
    tail -1 "$out/height.log"
    tail -1 "$out/uniform.log"
)
(
    cd twists
    python3 hilbert.py ../S3457.csv twists.csv --witnesses "$out/local.csv" > "$out/hilbert.log"
    sagerun hilbert_pari.py ../S3457.csv "$out/local.csv" > "$out/symbols.log"
    sagerun ellrank_direct.py ../S3457.csv twists.csv extra.csv > "$out/ellrank.log"
    grep 'dimension bound' "$out/hilbert.log"
    tail -1 "$out/symbols.log"
    tail -1 "$out/ellrank.log"
)
(
    cd genus2
    python3 rebuild_jets.py > "$out/rebuild_jets.log"
    python3 omissions.py > "$out/omissions.log"
    sagerun omissions_sage.py > "$out/omissions_sage.log"
    sagerun antipodal_pade.py > "$out/antipodal_pade.log"
    sagerun antipodal.py > "$out/antipodal.log"
    tail -1 "$out/omissions_sage.log"
    tail -1 "$out/antipodal.log"
    python3 directions.py jets.json --require-transverse > "$out/directions.csv"
    sagerun jet_sage.py ../S3457.csv jets.json > "$out/sage_jet.log"
    sagerun check.py > "$out/check.log"
    tail -1 "$out/sage_jet.log"
    tail -1 "$out/check.log"
)
(
    cd formal
    "${LEAN:-lean}" --version > "$out/version.log"
    "${LEAN:-lean}" -s 65536 Seventh.lean > "$out/lean.log"
    "${LEAN:-lean}" -s 65536 Disks.lean > "$out/disks.log"
    "${LEAN:-lean}" -s 65536 Antipodal.lean > "$out/antipodal-lean.log"
    python3 audit.py "$out"
)
python3 index_results.py --check

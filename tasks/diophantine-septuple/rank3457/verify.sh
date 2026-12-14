#!/bin/sh
# Offline verification from either the repository or the distributed archive.
set -eu
cd "$(dirname "$0")"
out=${1:-"$(mktemp -d)"}
mkdir -p "$out"
out=$(cd "$out" && pwd)
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
base=$(cd ../unbounded && pwd)
g=$base/genus2
c=$g/certificates
export PYTHONPATH="$g:$g/generator${PYTHONPATH:+:$PYTHONPATH}"
if [ -n "${SAGE_PYTHON:-}" ]; then
    export PATH="$(dirname "$SAGE_PYTHON"):$PATH"
fi
sagerun() {
    if [ -n "${SAGE_PYTHON:-}" ]; then "$SAGE_PYTHON" "$@"; else sage -python "$@"; fi
}
python3 inputs.py
python3 "$base/elliptic/verify.py" > "$out/height.log"
tail -1 "$out/height.log"
python3 divisors/powers.py > "$out/powers.log"
tail -1 "$out/powers.log"
python3 divisors/controls.py > "$out/controls.log"
python3 divisors/divisors.py 39 > "$out/divisors39.log"
tail -1 "$out/divisors39.log"
sagerun affine.py "$c/fast_cert.json" "$out/e1.json" > "$out/affine1.log"
sagerun affine.py certificates/second.json "$out/e2.json" > "$out/affine2.log"
sagerun affine.py "$c/S3348.json" > "$out/control.log"
for i in 1 2; do
    cmp "$out/e$i.json" "certificates/e$i.json"
    grep -F 'finite 89 variables 360 equations 358 rank 353 augmented 353' "$out/affine$i.log"
done
grep -F 'finite 20 variables 84 equations 82 rank 77 augmented 78' "$out/control.log"
(
    cd quadratic
    python3 checktiny.py "$c/fast_cert.json"
    python3 checkaligned.py "$c/fast_cert.json"
    sagerun twistpt.py > "$out/quad.log"
)
sagerun verify_twists.py > "$out/twists.csv"
cmp "$out/twists.csv" twists.csv
(
    cd ..
    python3 rank3457/check_binary.py > "$out/binary.log"
    sagerun rank3457/crosscheck.py > "$out/crosscheck.log"
)
cat "$out/binary.log"
tail -2 "$out/crosscheck.log"
"${LEAN:-lean}" -s 65536 formal/Masks.lean > "$out/lean.log"
cmp "$out/lean.log" logs/lean.log
cat "$out/lean.log"
echo 'S3457. The checks passed. The rank over Q is still bounded by 1 and 3.'

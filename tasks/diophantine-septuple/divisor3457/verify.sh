#!/bin/sh
# Use SageMath's Python with the companion research directories in place.
set -eu
cd "$(dirname "$0")"
case "${1:-audit}" in
  audit|full) ;;
  *) echo "Use sh verify.sh [audit|full]" >&2; exit 2 ;;
esac
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
work="$(mktemp -d)"
trap 'rm -f "$work/sieve" "$work/fields" "$work/fields.json" "$work/supports.json"; rmdir "$work"' EXIT
"${CXX:-c++}" -std=c++17 -O3 sieve.cpp -o "$work/sieve"
"${CXX:-c++}" -std=c++17 -O3 fields.cpp -o "$work/fields"
python3 -B controls.py "$work/sieve"
python3 -B fields.py "$work/fields" --output "$work/fields.json"
cmp "$work/fields.json" fields.json
python3 -B verify_twist.py
for n in 2008984849 3309603529 4523473849; do
    python3 -B verify_twist.py "twist-$n.json"
done
python3 -B audit.py
if [ "${1:-audit}" = full ]; then
    python3 -B search.py "$work/sieve" --output "$work/supports.json"
    cmp "$work/supports.json" supports.json
fi
printf '%s\n' "S3457 divisor checks passed (${1:-audit})."

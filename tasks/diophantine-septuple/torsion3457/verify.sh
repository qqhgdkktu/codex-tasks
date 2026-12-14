#!/bin/sh
# Use a Sage-enabled Python with its bin directory on PATH for the full check.
set -eu
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export PYTHONDONTWRITEBYTECODE=1
py=${PYTHON:-python3}
case ${1:-full} in
  full|core) ;;
  *) echo 'usage: sh verify.sh [core|full]' >&2; exit 2 ;;
esac
"$py" base/verify.py > "$work/legacy"
sed '/^M /d' "$work/legacy"
"$py" check.py
"$py" groups.py
"${CXX:-c++}" -std=c++17 -O3 -Wall -Wextra -pedantic lift.cpp -o "$work/lift"
for h in 1 2 3; do "$work/lift" "lift$h.txt"; done
# Removing the very first lifting test must break the proof.
sed '2s/^2 1 139 24$/2 1 13 6/' lift3.txt > "$work/broken"
if "$work/lift" "$work/broken" > /dev/null 2>&1; then
    echo 'negative control accepted' >&2
    exit 1
fi
echo 'Altered first lift rejected'
"$py" consequences.py
"$py" disks.py
"$py" tangent.py
if [ "${1:-full}" = full ]; then
    "${LEAN:-lean}" Orbit.lean
    sagepy=${SAGE_PYTHON:-python3}
    "$sagepy" sage_verify.py
    "$sagepy" sage_groups.py
    "$sagepy" sage_lie.py
    "$sagepy" ranks7.py
    "$sagepy" pade83.py
    "$sagepy" replay.py 3 2 1
fi

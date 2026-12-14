#!/bin/sh
# Pass an existing directory containing the two pinned CSVs.
# If omitted, download only the two data supplements via general/data.py.
set -eu
root=$(pwd)
log="$root/logs"
src="$root/last-pair"
out=$(mktemp -d "$root/replay-catalogue.XXXXXXXX")
if [ $# -gt 0 ]; then
    data=$(cd "$1" && pwd)
else
    data="$out/data"
    python3 "$root/general/data.py" "$data"
fi
cd "$out"
python3 "$src/screen.py" "$data" >screen.log
python3 "$src/profiles.py" "$data" >profiles.log
cmp screen.csv "$root/tables/screen.csv"
cmp profiles.csv "$root/tables/profiles.csv"
python3 "$src/pairs.py" "$data" --inverse --height 200 >run.log
cmp run.log "$log/inverse/run.log"
cmp last.csv "$root/tables/last.csv"
# If GMP is outside the standard search paths set CPPFLAGS and LDFLAGS.
c++ -std=c++17 -O3 ${CPPFLAGS:-} "$src/replay.cpp" ${LDFLAGS:-} -lgmp -o replay
./replay > replay.log
cmp replay.log "$log/inverse/replay.log"
python3 "$src/closure.py" . >closure.log
cmp closure.log "$log/closure.log"
cmp bases.txt "$root/tables/bases.txt"
test ! -s growth.txt
test ! -s seven.txt
python3 "$src/audit/recheck.py" vertices.txt edges.txt "$data/census.csv" "$data/bank.csv" --extra >recheck.log
cmp recheck.log "$log/recheck.log"
echo "The graph, last pairs, all five rules and independent checks agree."
echo "Replay directory $out"

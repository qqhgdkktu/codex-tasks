#!/bin/sh
# Run from the extracted archive root. The fixed-sextuple calculation is offline.
set -eu
root=$(pwd)
log="$root/logs"
src="$root/last-pair"
out=$(mktemp -d "$root/replay-fixed.XXXXXXXX")
cd "$out"
python3 "$src/residues.py" >sieve.in
python3 "$src/residues.py" control >control.in
cmp sieve.in "$log/sieve.in"
cmp control.in "$log/control.in"
c++ -std=c++17 -O3 "$src/euclid.cpp" -o euclid
./euclid <sieve.in >sieve.log
./euclid <control.in >control.log
cmp sieve.log "$log/sieve.log"
cmp control.log "$log/control.log"
c++ -std=c++17 -O3 "$src/audit/s3457.cpp" -o check3457
python3 "$src/audit/s3457.py" "$src/audit/S3457.csv" ./check3457 >recheck.log
cmp recheck.log "$src/audit/s3457.log"
c++ -std=c++17 -O3 "$src/graphs.cpp" -o graphs
./graphs >graphs.log
cmp graphs.log "$log/graphs.log"
echo "The two fixed-sextuple calculations, control and graph profile audit agree."
echo "Replay directory $out"

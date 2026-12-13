# An antipodal quintuple and restrictions on rational Diophantine septuples

Mikita Aharodni · 13 December 2026 · Research note for technical review

For a fixed rational Diophantine quintuple, every common extension other than zero and the given sixth entry has reduced denominator greater than $10^{872}$. The unrestricted septuple problem remains open.

[Preprint](antipodal.pdf) · [LaTeX](antipodal.tex) · [По-русски](RESULT-RU.md) · [Reproduction archive](antipodal-reproduction.zip?raw=true) · [Checksums](SHA256SUMS)

Run the commands below from the root of the extracted reproduction archive. It contains the directory layout, inputs and recorded results used for this paper.

## 1. Shortest path to the main numerical theorem

The principal arithmetic check requires only Python 3.10 or later. It does not import Sage or execute material from external supplements. The saved files in the build directory are evidence inputs. A second directory receives fresh outputs.

```sh
d=build/general-20261213
mkdir -p replay
python3 check.py general/38081.json --size 6
python3 general/verify.py --sample
python3 general/factors.py "$d/ranks.json"
python3 general/descent.py "$d/ranks.json"
python3 general/sieve.py "$d/ranks.json" 7,11,19,13,21,25,14,22,26,28,15,23,27,29,30 8 2500 replay/sieve.json
cmp "$d/sieve.json" replay/sieve.json
python3 general/independent.py "$d/ranks.json" replay/sieve.json
python3 general/cross_ratios.py
python3 general/ratio_control.py
```

Look for 15 out of 15 pairs, rank lower and upper sums both 57, 346 primes, pivot 107 with residues 0 and 13, and 300 forced primes on each branch. The candidate denominator is strictly larger than 10^872 except at the two boundary extensions. The order of the 15 masks in the transcript is the order of the computed curves even when the input list is permuted. The independent computation repeats the prime sets and branches. Its assertion concerns the forced residues. It does not require the redundant coefficient counts for two different choices of generators to be identical.

To check any proposed 7-tuple, supply seven lines of integer or signed fraction strings to `python3 general/verify.py`. A successful run must print all 21 roots. The original checker accepts a JSON array of seven strings via `python3 check.py candidate.json`. Zero elements and repeated elements fail. A zero pair root is allowed.

## 2. Algebraic ranks, geometric ratios and Lean

The experiments used SageMath 10.10, PARI 2.17.4 and Lean 4.36.0. Use the Python interpreter in an activated SageMath environment for the first five commands below. The elliptic rank computations use algebraic descent. No BSD or analytic-rank assumption is used.

```sh
python3 general/ranks_sage.py replay/ranks.json
python3 general/factors.py replay/ranks.json
python3 general/descent.py replay/ranks.json
python3 general/auxiliary_sage.py
python3 general/gp_verify_sage.py 160 "$d/gp160.json" "$d/twist160.json" "$d/rest160.json"
python3 general/run_lean.py lean replay/print.log
tectonic -o replay general/antipodal.tex
```

The two fixed curves in the single-shift argument have rank zero and torsion orders 8 and 1. The geometric-ratio check regenerates 15,610 signed ratios, recomputes 16,377 rank-zero decisions and discharges 249 further obligations locally. It checks every required rational square class. The triple of JSON files is a certificate of choices of projections. If a PARI version fails to return a proven upper bound of zero the verifier stops. An inconclusive rank is not an exclusion. The code accepting a proof uses Sage and PARI as mathematical software, not a second proof kernel. The independent replay uses PARI again. Versions may change the particular points returned when rebuilding rank witnesses.

The Lean driver builds the original certificate lemma in a fresh directory, checks the eight declarations of this study and displays their axiom dependencies. They are `propext`, `Classical.choice` and `Quot.sound`. The two companion lemmas explicitly require their displayed nonvanishing and algebraic hypotheses. The geometric arguments and external enumeration are outside Lean.

To reconstruct the choice of elliptic quotients from scratch, run in a new directory using the same Sage environment. The first two commands can also use regular Python.

```sh
python3 general/progressions.py 80 replay/gp80.json
python3 general/twists.py replay/gp80.json replay/twist80.json
python3 general/finish_gp.py replay/twist80.json replay/rest80.json
python3 general/extend_gp_sage.py replay 80 160
python3 general/gp_verify_sage.py 160 replay/gp160.json replay/twist160.json replay/rest160.json
```

## 3. Direct searches and the catalogue comparison

The two public CSV inputs are optional for the main proof. The first command downloads the supplements to the build directory if absent, pins their versions and verifies the hashes of the named CSV members. No third-party program in a supplement is run. The list of 211 paper titles in `index.csv` is a discovery index from 13 December 2026, without any implication that all 211 papers are correct.

```sh
python3 general/data.py
python3 general/graph.py replay/graphs.json
python3 general/benchmark.py cal replay/cal.json
python3 general/benchmark.py compare replay/compare.json
python3 general/controls.py replay
python3 general/collisions.py replay/first.json
cmp "$d/first.json" replay/first.json
```

The graph tests use heights of edge roots rather than heights of entries. The calibration selects the best centre on each of 72 signed controls and can only measure recovery on known targets. The small comparison uses all 91 positive reduced bases of height at most 12 in a pilot, then 24 bases per arm. The equal-cost proxy is the number of possible unordered vertex pairs, excluding pilot cost. It is not identical wall time. The smooth arm restricts the prime factors of n, |m−n| and m+n to at most 79. None of the three routes is exhaustive outside its stated box.

## 4. The Gaussian searches

```sh
c++ -O3 -std=c++17 general/bucket.cpp -o replay/bucket
replay/bucket 16 500000 281 > replay/control.txt
replay/bucket 500 10000000 0 > replay/full.txt
python3 general/antipodal.py replay/full.txt 10000000 replay/full-res.json
replay/bucket 1500 6000000 0 500 > replay/wide.txt
python3 general/antipodal.py replay/wide.txt 6000000 replay/wide.json
cmp "$d/full-res.json" replay/full-res.json
cmp "$d/wide.json" replay/wide.json
```

The extended compiler path uses unsigned 128-bit products. For the supplied limits all integer tests fit. Floating-point square roots only seed a corrected integer root and never decide equality. In the first scan the multiplier products already fit in 64 bits. Both stages retain both orientations of the ratios. A trial is the ordered pair (B,h) with B>1 and h in the same square class. We check the second slope B²/h without a height bound on it. Identity orientations are counted among the trials but never among the reported hits. The second stage considers distinct r,s drawn from h/B or B/h, asks for Brs in the same class and then tests the four slopes d,dr,ds,drs when at least one lies in the chosen box.

For an independent weaker bound on the same core, compile the two lattice enumerators. They use 128-bit integers and no external libraries.

```sh
c++ -O3 -std=c++17 general/lattice.cpp -o replay/lattice
c++ -O3 -std=c++17 general/continued.cpp -o replay/continued
for c in 4 5
do
  replay/lattice "$c" 2 > "replay/diskrun$c.txt"
  replay/continued "$c" 2 > "replay/diskcf$c.txt"
  replay/lattice "$c" "$c" > "replay/tinyrun$c.txt"
  replay/continued "$c" "$c" > "replay/tinycf$c.txt"
  replay/lattice "$c" "$((c+3))" > "replay/run$c.txt"
  replay/continued "$c" "$((c+3))" > "replay/cf$c.txt"
done
python3 general/lattice_check.py replay
```

For a primitive slope M/N with M²+N² = 38081 ℓ², the Gaussian factorizations of 113 and 337 give M+iN up to signs as β(u+iv)² with β represented by (184,65), (65,184), (191,40) or (40,191). Conjugation and swapping absolute coordinates account for units. The parity of the primitive norm forces ℓ = u²+v² odd. In the general bucket search the ramified factor 2 is absorbed by the squarefree part if both components are odd. For each f=e/g in the slope list of Section 2, the integer 38081((gM)²+(eN)²) must be a square.

Enumerate every permitted projective residue line at each selected prime, including infinity. A tuple of lines gives a lattice of index L, the product of those primes. Two independent vectors of squared length below L would have a nonzero determinant divisible by L but smaller than L in absolute value. A primitive candidate below that bound is therefore the unique shortest vector up to sign. One enumerator uses exact Lagrange reduction. The other writes the lattice as (Qz+Rk,Pk) with PQ=L. The length bound implies |R/Q−(−z/k)| < 1/(2k²) for k≠0 by the arithmetic-geometric mean inequality. Hence the reduced fraction is a convergent. The case k=0 is checked separately. Neither implementation discards a residue merely because its radicand vanishes. The small disk is also checked by direct enumeration.

To transfer the bound, put a=A/C and V=A²N²−C²M². Then t=V/(AC(M²+N²)). Since N is coprime to M²+N², gcd(V,M²+N²) = gcd(A²+C²,M²+N²). Also A²+C²=38081·409². Thus the reduced denominator of t is divisible by (ℓ/gcd(ℓ,409))². The quantity inside the square is 1 modulo 4. Filtering is performed before eliminating repeated nonprimitive Gaussian representations. Sixteen surviving records for the first five elements represent just two t-values. Eight records for all six represent one t-value. These auxiliary bounds are superseded by the shared-coordinate sieve.

## Scope

The note has not been externally reviewed. One exact seven-element witness would suffice for a positive answer. No finite range or list of shapes here proves a universal negative answer.

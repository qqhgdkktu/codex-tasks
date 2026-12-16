C11 | Three copies of the input | Technical verification files | 2026-12-16

Claim. The strict quadratic test at block length four has the same threshold
as at block length three. The overall unassisted capacity threshold is open.
See ../../../paper/four-use.tex for the proof and error estimates.
No external review or Lean formalization is claimed for this result.

Verification in this unpacked directory
    shasum -a 256 -c SHA256SUMS
    python3 -B check.py
Run WITHOUT optimization (-O or -OO). The assertions are part of the proof.
Tested with Python 3.12.12, NumPy 2.3.5, SciPy 1.16.3, python-flint 0.9.0,
and Apple clang++ with C++17. The optional environment variable CXX can give
the compiler path. No network, repository, optimizer or GPU is needed.
If needed, install the pinned packages in an isolated environment
    python3 -m pip install -r requirements.txt
The default check compiles dot.cpp in a temporary directory on macOS/Linux.
The optional command python3 -B check.py --fast uses ordinary binary64 dot
products instead. Use the default mode to recheck the result with integers.

The endpoint proof requires the checks through the line
    FINITE CHECKS FOR THE ENDPOINT PASS
Additional validation ends with
    ALL CHECKS PASS
The elapsed times will vary. This is a finite verifier, not a proof assistant.
Read the derivations in the note to assess the continuous implications.

Files
    local.py, exact3.py     five-spin basis, exact coefficient operations,
                            separate rational and nonextension checks
    state.py                interval contraction around a three-use zero
    spans.py, valid.py      critical spans, positive margins, norm bounds
    tangent_rank.py         21 independent tangent directions
    maps.py, gap.py         dyadic lower bound on 2531 singular values
    dot.cpp, product.py     large dense integer products
    independent.py          Pauli checks and regression controls
    check.py                entry point
    equality.json           four orbit coefficient lists at scale 2^160
    seed.npz, fill.npy      dyadic inputs at scale 2^25 for the rank estimate
    old-dual4.json          two-copy dual object from the prior calculation
    separator.json          two-copy separating functional
    tight2.json             backup strict certificate at q = 0.221392228
The last three data files are not needed for the exact endpoint proof.
The older two-copy calculation checked the old dual's feasibility and
objective separately. Here only nonextendibility of those specific entries
is checked.

Conventions
    Local order is operator row, operator column after multiplication by J
    on the vectorized leg, then inputs 1, 2 and 3. Labels 0,1,2 encode spins
    1/2,3/2,5/2. Groups P,Q,Z,D in equality.json correspond to no transpose,
    all three copies, copy 1, and copies 2 and 3 respectively. In code the
    positions of the input factors are 2,3,4 (zero based). All coefficient
    lists use tables() from exact3.py except the older two-copy data.
    Stored numerical seeds are not assumed to be accurate or orthogonal.

Reproduction scope
    The optimization history is not required for checking a certificate.
    The code regenerates the bases, physical operator, critical vector box,
    projections, tangent test and rounded maps directly from these files.
    The search used a log-determinant barrier on the matrix inequalities
    dual to the four terms in section 3, then projections and repeated
    weighted least-squares corrections on the supports of section 6.
    The final correction in section 7 is an existence argument, not a
    rounded matrix claimed to have an exactly zero residual.

# Can a triangular pair be extended when the parameter has split prime factors?

[Proof and prior work](SPLIT.md) · [Character and cycle checks](check_split.py) · [Second enumeration](check_periods.py) · [Original paper](https://arxiv.org/abs/2611.25270v1)

**Research note, 14 December 2026.** A proposed density-one theorem for a family outside Conjecture 1.3. The unrestricted extension problem for split parameters remains open here.

**Follow-up, 15 December 2026.** A [separate argument using the smaller entry](height/) bounds the number of parameters that could admit a quadruple. The proposed computer-assisted proof handles all 88 split primes through 2000 where divisibility fails, as part of the full odd range through 2000. It leaves the unrestricted problem open.

## Question and result

Let $`p\gt1`$ be odd and $`n=(p^2-1)/8`$. For a triangular $`D(n)`$-quadruple $`\{n,2n,c,d\}`$, the four entries must be distinct positive integers and each product of two different entries plus $`n`$ must be triangular.

Suppose $`p`$ is a split prime, meaning $`p\equiv1,7\pmod8`$. At such primes, the usual argument modulo $`p`$ breaks down. For instance, $`p=7`$ gives the triangular triple $`\{6,12,5\}`$ even though $`49\nmid5`$.

The [argument](SPLIT.md) shows that in each of the two prime classes, for a proportion tending to one, **every** possible third entry is divisible by $`p^2`$. It uses characters at auxiliary primes dividing $`p^2-1`$ to test an entire Pell orbit at once. The result also holds for $`p=m^h`$ with fixed $`h`$ and a fixed positive number of split prime factors of the odd integer $`m`$, counted with multiplicity. There is no bound on its inert part.

The [two-entry obstruction](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/INERT.md) of [@orda-aska](https://github.com/orda-aska) then excludes a fourth entry in these cases. The divisibility proof does not depend on that obstruction. A separate period test decides the divisibility question for any given parameter. The small-prime counts below give a finite comparison.

## Reproduction

Run in this directory with Python 3.12 or later and the standard library. The recorded runs used CPython 3.14.2.

```sh
python3 -I -B check_split.py
python3 -I -B check_periods.py
```

- The first program checks six certificates and tests 26 unbalanced Pell orbits. It also checks two exceptional triples. For the 146 split primes up to 2000, exactly 58 force divisibility and seven admit the cubic character certificate. For the remaining 88 primes, failure of divisibility leaves the quadruple question undecided.
- The second program reproduces the count of 58 using reduced representatives and a recurrence on consecutive Pell coefficients. For a positive representative $`T+S\sqrt2`$ of norm $`-p^2`$, multiplication by $`3+2\sqrt2`$ moves it into the interval $`(p/(1+\sqrt2),p(1+\sqrt2)]`$ using a suitable integer power. Equivalently $`p/\sqrt2\lt S\le p`$, with $`(-p,p)`$ omitted. Taking both signs of $`T`$ away from the endpoint accounts for backwards translates by conjugation and sign. At the endpoint the two directions have the same second coordinates.
- It compares these lists with 4,950,000 direct tests for odd parameters from 3 to 199 and entries from 1 to 50,000, finding the same 27 hits for the two triangularity conditions. It also checks the sizes of all fibers of the norm and character maps over the five auxiliary fields used in the certificates.

## Scope and credits

Mikita Aharodni initiated this investigation and is sharing the argument for review. OpenAI Codex developed the argument, searched the literature and wrote and ran both checks in the same session. [Filipin, Fujita and Jurasić](https://arxiv.org/pdf/2611.25270v1#page=2) posed the odd-index prime case. [Cinna Davis’s project](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/PROOF.md) treats that case, and the [composite supplement](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/INERT.md) supplies the final obstruction.

The two programs check finite statements. The density proof and the [comparison with prior work](SPLIT.md#scope-and-prior-work) are written arguments. The [written AI review of this argument](https://github.com/1337isnot1337/solved-conjectures/pull/2405#issuecomment-7724909148) predates the height follow-up. Neither note claims peer review, formal verification or priority.

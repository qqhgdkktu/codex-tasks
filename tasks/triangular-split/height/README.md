# How often can a triangular pair extend?

[Proof](HEIGHT.md) · [Audit and prior work](AUDIT.md) · [Original paper](https://arxiv.org/pdf/2611.25270v1#page=2)

**Research note, 15 December 2026.** A proposed bound on the number of parameters admitting a quadruple, with a separate computer-assisted result for the first 999 odd parameters. The question for every split prime remains open.

## Question and results

For odd $`p\gt 1`$ put $`n=(p^2-1)/8`$. A triangular $`D(n)`$-tuple consists of distinct positive integers such that each product of two different entries plus $`n`$ is triangular. How many $`p\le H`$ allow $`\{n,2n\}`$ to extend to a quadruple?

We propose the following bounds for every fixed $`\eta\gt 0`$.

- Among **all odd parameters**, at most $`O_\eta(H^{2/3+\eta})`$ admit an extension.
- Among **primes**, at most $`O_\eta(H^{1/2+\eta})`$ admit one.
- For every odd $`3\le p\le2000`$ we exclude extensions with **no search cap on either extra entry**. This last result uses both the analytic argument and exhaustive finite checks.

The motivating example is $`p=7`$. The triple $`\{6,12,5\}`$ works although $`49\nmid5`$. The [earlier divisibility question](https://github.com/1337isnot1337/solved-conjectures/pull/2405) tests every third entry at a given parameter. Here we only need the smaller new entry $`c`$ of a hypothetical quadruple. First we bound its height $`T=\sqrt{2(p^2-1)c+p^2}`$ by $`p^{20}`$. Then we count parameters admitting even one third entry below that height. This counting lemma also works for any fixed exponent $`K\gt 1`$ in place of 20 and can be read independently in §§1–2.

## Reproduction

Use Python 3.11 or later with the standard library, from this directory. The working file is generated locally. A fresh temporary directory keeps it outside the checkout.

```sh
work=$(mktemp -d)
python3 -I -B check_range.py > "$work/receipt.json"
python3 -I -B replay.py "$work/receipt.json"
python3 -I -B check_bounds.py --direct "$work/receipt.json"
```

The [generator](check_range.py) enumerates 2,631 reduced seeds and 963 smaller entries. The [replay](replay.py) rebuilds the census by primitive Pythagorean triples and checks each supplied modular witness. The [bounds check](check_bounds.py) tests the short forms, numerical constants and small-order residue matrices. Its optional direct scan uses triangular numbers through the original tuple definition. The [audit](AUDIT.md) describes the checks and expected counts.

## Credits and status

Mikita Aharodni initiated this investigation and is submitting the argument for review. OpenAI Codex developed the proofs, searched for overlap and wrote and ran the checks. The analytic construction adapts [the proof in Cinna Davis’s project](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/PROOF.md). The small cases use [Matveev’s estimate in the form of Bugeaud, Mignotte and Siksek](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n3-p05.pdf#page=21). The audit and both implementations come from the same AI assistant. There is no independent review, formal verification in Lean or claim of priority.

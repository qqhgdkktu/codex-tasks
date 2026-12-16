# Correction to the ramified local calculation for S3457

**Mikita Aharodni**

16 December 2026 · Research branch

The preliminary calculation of 15 December used the norm of a base-field unit to test its square class in a ramified quadratic extension. This loses the residue character, since the norm of a base-field element is its square. An enlarged set of restriction equations for the [next descent](../lift3457/) exposed the error. All tables and preprints in the present package use the corrected convention.

## Local calculation

Let $K$ be a local field of odd residue characteristic with uniformizer $\pi$. Suppose $r=\pi^{2n+1}u$, with $u$ a unit. Put $w=\sqrt r/\pi^n$, so that $w^2=\pi u$. Write a nonzero element as $a+bw$ and take $cw^j$ to be the term of smaller valuation. The two possible valuations have opposite parity. If $t=v_K(c)$, division by $w^{2t+j}$ leaves residue

$$
\overline{(c/\pi^t)u^{-t}}.
$$

Its quadratic character and the bit $j$ determine the class. In $\mathbb Q_5(\sqrt{10})$, for example, the element $5$ has even valuation but the remaining unit $1/2$ is a nonsquare. The previous test lost this bit.

## Consequences and checks

* In the seven [weight tables](../tower3457/weights.py) the square count is 7,828 out of 26,520, replacing 8,390. The [norm and trace check](../tower3457/ramified.py) tests 360 examples and 2,496 weights in 78 branches. See the [run record](../tower3457/logs/ramified.txt).
* In the global ledger, 54 individual signs changed in 39 rows over 27 rational places. Sixteen place products changed sign. The corrected number of negative products is **222 of 437**, replacing 226. The global sign remains positive. There are 2,346 negative individual signs out of 9,032. This affects the local data, while the conclusion on the 16-Selmer group is unchanged.
* The original restriction equations alone did not expose the defect. The [enlarged computation](../lift3457/recover.py) now checks consistency in two orders and rejects loss of the ramified unit bits. The [primary](logs/full-local.log) and [higher-precision](logs/full-second.log) reconstructions both give the corrected sign counts. They use the same geometric models. Their agreement does not independently prove those models.

The [preprint](pairing.pdf), [place products](data/places.csv) and [Lean sum](Ledger.lean) supersede the corresponding preliminary versions. The next Cassels–Tate entry is still unknown.

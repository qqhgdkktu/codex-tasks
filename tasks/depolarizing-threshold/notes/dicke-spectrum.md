# Reading the spectral checks

The numerical input is the explicitly normalized, finite pair of Dicke combs in Section 1. The center 960 control uses the distinct unmodified law specified in Section 5. The dimension D counts retained levels starting at zero. The output also has a flag. The value printed as Ic by the scripts is the coherent information of the **decoded limit** including that flag. Section 5 supplies the finite-length deduction.

## Primary calculation

[edge.py](../audit/edge.py) convolves the loss and amplifier kernels at fixed level difference. It passes each of six positive semidefinite blocks through the verified lower-spectrum routine in [spectrum.py](../audit/spectrum.py). This latter file is byte-identical to [the original helper](https://github.com/qqhgdkktu/depolarizing-threshold/blob/c396ef6f771e432eb99e3e8458dbebfa7a4c610d/audit/spectrum.py). Its own legacy command line concerns the first note. Use edge.py for this note.

The thin factor and Ritz basis are proposals. The proof uses their residuals against interval matrices. The computed lower eigenvalues are sent between workers as exact dyadic mantissa and exponent pairs. The missing trace includes discarded directions and flag mass. The entropy error is at most Δ log₂(d/Δ) in the full dimension. For the main calculation the dimensions are 1156 and 2312. The guard run changes precision from 640 to 704 bits and the pivot cutoff from 10⁻¹⁶⁵ to 10⁻¹⁷⁴.

## Second calculation

[dicke_alternative.py](../audit/dicke_alternative.py) has no imports from the primary implementation. It constructs normalized probabilities, translates two polynomials and uses another ordering of the joint basis. It certifies a complete trial decomposition of each small Gram matrix by a Frobenius residual and an orthogonality error. It accounts for omitted directions, including zeros, through an absolute eigenvalue bound of 10⁻¹⁵⁰. The flag is covered by a separate trace estimate. No eigenvalue gap assumption enters either residual proof.

A preliminary direct attempt using the interval eigensolver to isolate all roots of the small Gram matrices at 704 bits returned a failure to isolate eigenvalues. It supplied no certified interval and is not used as evidence. The two supplied calculations instead recheck the proposed decompositions against the original matrices. The second program tests all three charges and both traces before accepting the target interval.

## Boundaries of the tests

The wider cutoffs define another finite input and decoder. They leave the sign and displayed leading digits unchanged. The negative control is specific to its input, decoder and cutoffs. Neither comparison proves monotonicity in the center. The shift to 550 came from an exploratory search. There is no claim of optimality or priority.

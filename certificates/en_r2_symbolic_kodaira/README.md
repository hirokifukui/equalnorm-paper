# en_r2_symbolic_kodaira — Kodaira census of the base-x0 fibration (Certificate D1-1 in the manuscript) [MC]

**Software / node.** Magma V2.29-7 on A9, launched from logos 2026-08-25T16:05:14 (`.meta`); script `en_r2_symbolic_kodaira.m` (ASCII), log `en_r2_symbolic_kodaira.log`. The discriminant factorisation is also a Lean theorem (`EqualNorm.discriminant_factorisation`, `lean/`).

**Predicates checked (anchored lines `EN-R2-K ...`).**
- Weierstrass invariants of `J_lambda: Y^2 = X^3 - 27 I X - 27 J` over `Q(i)(lambda)(x)`: `deg I = 8`, `deg J = 12`, `I` displayed; `I(i) = 256 m0^4` and `I(0) != 0` (`c4` nonzero at `x = 0, infinity` and at `x = +-i`).
- **K69**: the resultants `Res_x(I, r_{e,d})` for the four residual factors `r_{e,d}` of the degree-8 factor: nonzero, so every root of the discriminant off `x = +-i` is a multiplicative (`I_1`) fibre generically (`nonzero: true`, 8 lines), i.e. Kodaira configuration `2 I_8 + 8 I_1` (Theorem D1(i)).
- **K71**: on each of the four walls the residual polynomial acquires one double root (`I_1 + I_1 -> I_2`), giving `2 I_8 + 2 I_2 + 4 I_1` (Theorem D1(ii)); the lines record the wall, the sign pair and the double root `x = +-1`.
- **K72**: on the pair locus `l2 = +- l1` the residual degenerates by the factor `(l1 + d l2)`, `I(0) = 16 w1^4` (Theorem D1(iii)).
- **K73**: factorisation of `X^3 - 27 I X - 27 J` over `Q(lambda)(x)`: one linear factor, so the generic 2-torsion of `J_lambda` over `Q(lambda)(x)` is exactly `Z/2` (Theorem D1(v)); the full pair-locus torsion is in `en_r2_pair_Z4` (Certificate D1-2) and `en_r3_pair_torsion` (Certificate D1-3), as line **K75b** records.

**Why this proves the theorem.** Kodaira types of multiplicative fibres are read off the discriminant orders together with `c4 != 0`; the trivial rank is then Shioda–Tate.

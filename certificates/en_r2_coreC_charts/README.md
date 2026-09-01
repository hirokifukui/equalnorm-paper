# en_r2_coreC_charts — tacnode charts C1–C4 (Certificate A-2 in the manuscript) [MC]

**Software / node.** Magma V2.29-7 on A9, launched from logos 2026-08-25T15:20:05 (`.meta`); script `en_r2_coreC_charts.m` (ASCII), log `en_r2_coreC_charts.log`.

**Predicates checked (anchored lines `EN-R2-C1..C4`).**
- **C1** (Lemma A5): the primary decomposition of `(D+, D-)` has 4 components, each of colength 2, supported at the tacnodes `(+-i, +-i)`; total length 8.
- **C2** (Lemma A5): at each tacnode the tangency coefficient `w = +-8 l1 l2 / l0` (the order-2 vanishing of `D-` along `D+` in the tangent coordinate), with the sign pattern `+,-,-,+` for `(i,i), (i,-i), (-i,i), (-i,-i)`.
- **C3** (Lemma C-fix): the tangent-cone conic `C_p` at a tacnode has matrix determinant `v w m2` (nonzero off the walls), its section by `{x=0}` is `-v Up^2 + Um^2`, and the point `[1:0:0]` does **not** lie on `C_p` (`[1:0:0] on C ? false (value = -w*m2 ...)`), which is the non-incidence used for the fixed-point count of the symplectic involution.
- **C4**: the induced action of the involution on `C_p` and its fixed points (lines following C3).

**Why this proves the lemmas.** C1/C2 are the tacnode data of Lemma A5 (length, tangency order, leading coefficient); C3/C4 are the conic data of Lemma C-fix.

**Controls.** The `false` line for `[1:0:0]` is the intended negative (non-incidence) and is anchored as such; the four tacnodes are computed independently and must give the symmetric sign pattern.

# en_r3_contact_identity — the contact identity and the contact section (Certificate CS-1 in the manuscript) [MC]

**Software / node.** Magma leg: V2.29-7 on A9, launched from logos 2026-08-25T19:11:06 (`.meta`); script `en_r3_contact_identity.m`, log `en_r3_contact_identity.log` (anchored lines `EN-R3-CI ...: true`). Sage leg (10.8, logos): `en_r3_contact_identity_check_b.sage`, log `en_r3_contact_identity_check_b.log` (ends `EN-R3 CONTACT IDENTITY SAGE DONE`). The first Sage attempt `en_r3_contact_identity_check.sage` stopped with a `KeyError: 'X'` in a substitution (its log is kept as a record of the failed run; it is not cited); `_check_b` is the corrected leg. The identity is also a Lean theorem (`EqualNorm.contact_identity`).

**Predicates checked.**
- `(x-a)^4 Delta(x, (ax+1)/(x-a))` is a polynomial (clearing of the contact substitution `t = t_a`).
- **S_IDENTITY** (Theorem D2-CS(i)): `Q_n^2 - 4 P_n^2 - (x^2+1)^2 H_a^2 = -(a^2+1)(x^2+1)^4 (A_- a^2 + A_+)` as polynomials in `Q[lambda, a, x]`.
- **NEGCTRL**: with `H` perturbed the identity fails (`identity fails: true`) — planted negative control.
- Core B / Core A boundary values: `D_s(i,t) = 2 s l0 i (1+t^2)`, `D_s(x,i) = 2 s l1 i (1+x^2)` (and the swapped `l0/l1` versions are `false`: this caught the `lambda0/lambda1` swap of E-R3-3), leading coefficients `l2(1+t^2) + 2 s l1 t`, `l2(1+x^2) + 2 s l0 x`.
- Specialisations: at `(1,3,7)` (`a^2 = -11/15`) the quartic `(x-a)^4 Delta` is the square `((x^2+1) H_a)^2` (Theorem D2-CS(ii) at a fibre); at `(1,1,1)` (`a^2 = 3`) and on the wall `(1,2,3)` (`t = 1/x`) the quartic is a square; residues mod 13 and mod 29 of `a^2` at five weights.

**Why this proves the theorem.** (i) is the identity; (ii) follows on `W'` where `A_- a^2 + A_+ = 0`; the specialisations are the worked fibres of the text.

# en_r20_ks21_hecke — KS §2.1 at the generic point of the H2 orbit representatives (Theorem M4(b), GPT R19 items 19-23)
**Claim.** The Kuwata-Shioda §2.1 change of variables is an identity and has fibre of degree 1 at the generic point of both
S3-orbit representatives of the level-2 Hecke divisor H2: the conic {w0^2 = 16 w1 w2} and the quartic Q0 (en_r19_phi2).
S3-equivariance (en_r18_moduli [MCx2]) carries the verdict to the remaining members of each orbit.
**Parametrisations (guess-then-verify; every load-bearing fact re-checked in-log).**
- Conic: [w0:w1:w2] = [4t : 1 : t^2]; D = (t-1)^2 (t^2-6t+1); the cover s^2 = t^2-6t+1 is rational via
  t = 2(3+m)/(1-m^2), s = 1+mt. alpha, beta in Q(m). Gates: cover relation, on-conic, root check, FIDELITY.
- Quartic: the degree-4 parametrisation found by Magma `Parametrization(Cq, Place(pt))` (embedded verbatim in the script and
  verified on-quartic in-log); on this component D is a PERFECT SQUARE in Q(m): sqrt(D) = (4/9)(m+4/7)(m^2-21m+6778/7)/((m-143/21)^2(m+159/7)),
  verified exactly in-log. alpha, beta in Q(m) with no field extension. Gates: on-quartic, sqrt exact, root check, FIDELITY.
**Fidelity gates.** Phi2(j(alpha), j(beta)) = 0 symbolically on each parametrised component (both legs) — this ties the pair
to H2. The v1 run (exploration/r20_phi2_prov/ks21_hecke_v1_wrong_sqrtD.m) had sqrt(D) off by the constant 4/9 (leading
coefficients dropped from the recon factorisation) and its quartic FIDELITY gate correctly FAILED — the (I)/(II) checks alone
pass for wrong pairs (they are universal identities), which is exactly why the fidelity gate is load-bearing.
**Checks (template = en_r18_ks21_divisors, both legs).**
- (I) identity Y^2 = X^3 + A X^2 + B X under the KS substitution, symbolic; NEGCTRL sign flip fails. Both legs.
- (II) fibre of (u, X, Y) at the generic point: Magma — saturation ideal equals <a1-x1, a2-x2, tt-t, rel_t> (degree 1),
  GENERIC over Q(m, x1, x2), both components; Sage — fibre dim 0, length 1, recovering the point, at three rational m per
  component (finite panels; the generic statement is the Magma leg, as in en_r18_ks21_divisors).
**Tag (r21 taxonomy, GPT R20 items 35-37).** Per-claim in ledger/CLAIMS_R20.yaml: fidelity and sqrt(D) symbolic in both
systems [MCx2]; KS 2.1 identity + fibre degree 1 at the generic point [MC — the identity component is also symbolic in the
Sage leg, the generic degree-1 component is Magma-only]; Sage three-point panels [MC-TEST].
**Role (items 38-39).** Degeneration control for the externally cited KS08 section 2.1 change of variables: the identity is
the external theorem (read verbatim, Phase -1); this certificate verifies that its specialisation to both H2 orbit
representatives does not degenerate (denominators nonzero, fidelity, fibre of degree 1 at the generic point).
**Legs.** en_r20_ks21_hecke.m = the v2 Magma script (A9, run_magma detached, .meta provenance; log scp verbatim);
en_r20_ks21_hecke_sage.sage (Sage 10.8, logos).


## v3 (r23, 2026-08-29) — printing only, mathematics unchanged

GPT R22 item 6 asks for the symbolic identity and the generic degree-one statement to be carried by separate
claims. In v2 both were printed on one line, so one anchor tested both booleans. v3 emits each predicate on its
own line and keeps the v2 combined line verbatim, so the anchors of CLAIMS_R21/R22 still resolve.

* `en_r20_ks21_hecke_v3.m` — Magma, A9 (V2.29-7), 0.68 s; log `en_r20_ks21_hecke_v3_magma.log`
  (round-trip md5 e674b09dba509dbb5a5af4b4b75a57d3, identical on A9 and on logos).
* `en_r20_ks21_hecke_sage_v3.sage` — Sage 10.8, logos; log `en_r20_ks21_hecke_sage_v3.log`.

Every predicate line of the v2 logs is reproduced verbatim in the v3 logs (checked line by line; the only v2
line not reproduced is the completion sentinel, renamed by design). The split makes the identity two-legged —
Magma symbolic and Sage symbolic — which the compound form could not express: it is recorded as
`KS21H_M_{CONIC,Q}_IDENTITY` [MCx2], with `_NEGCTRL` [MCx2] and `_DEGREE1` [MC] (Magma only) alongside.

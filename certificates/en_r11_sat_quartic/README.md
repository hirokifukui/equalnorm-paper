# en_r11_sat_quartic — free Mordell–Weil saturation kill test at λ = (1,3,7) (r11, 2026-08-27, Magma V2.29-7 on A9 [MC]; r12: second leg Sage 10.8 on logos, from scratch, Hensel/Padé criterion → [MC×2]; GPT R10 §7, E-R11-6/7, E-R12-2/3)
Question (UNDERFLOW (z), E-R10-5): d = [MW_free : ⟨T, S_a⟩] ∈ {1, 2, 4}, |disc NS(X̃_η̄)| = 16/d². If d > 1 there is an index-2 intermediate lattice, i.e. a section Q over
K̄(x) with 2Q = R for one of the six R ∈ {T, T+T₂, S, S+T₂, T+S, T+S+T₂} (T₂ the 2-torsion section; index 4 ⇒ index 2 first; the (a,b) ∈ {(1,0),(0,1),(1,1)} × ε ∈ {0,1}
classification re-derived by hand in r11 — HANDOFF r11 record).
Setting: the fibre (1,3,7) of en_r4_shioda_exact — K = Q(i, a₀), a₀² = −11/15, E = EllipticCurve(Hc, O) over K(x) (general Weierstrass model, a₆ = 0), T, S_a exact.
Test per R: the duplication quartic F_R(U) = (U⁴ − b₄U² − 2b₆U − b₈) − x_R·(4U³ + b₂U² + 2b₄U + b₆) (Silverman AEC III.2.3(d) for the general model; verified in the
log on the four points T, S, T+S, 2T). Its roots are the x-coordinates of the Q with 2Q = R. F_R has a root in K̄(x) iff some irreducible factor h of F_R over K(x), of
degree e in U, has exact constant field K′ of K(x)[U]/(h) with [K′:K] = e (E-R11-6; the relative degree is AbsoluteDegree(K′)/AbsoluteDegree(K)). Magma's
AlgebraicClosure/absolute bivariate factorization is not available over K (exploration/r11_probe/README.md), hence this criterion instead of GPT's "absolute factorization".
Auxiliary leg: DivisionPoints(R, 2) over K(x) (half-sections over K(x) only).
Fidelity gate (all true in the log): ĥ(T) = 1, ĥ(S) = 2, ⟨T,S⟩ = 1, Kodaira 2I₈ + 8I₁ (geometric fibre count from the place degrees), torsion Z/2 over K(x),
ĥ(R) = 1, 1, 2, 2, 5, 5 for the six targets (GPT R10 §7.2 table: ĥ(Q) would be ĥ(R)/4).
Result: **0 of 6 targets has a half-section over K̄(x)** — T and T+T₂: F_R = two irreducible quadratics over K(x), each with [K′:K] = 1 and genus 1; S, S+T₂, T+S, T+S+T₂:
F_R irreducible quartic over K(x) with [K′:K] = 2 and genus 1 (no U-linear factor over K̄(x) in either case); DivisionPoints over K(x) = 0 for all six.
**Verdict: no index-2 overlattice of ⟨T, S_a⟩ + torsion at (1,3,7), i.e. d = 1 at (1,3,7) [MC].**
Controls: positive R = 2T, 2S — F_R(x(P)) = 0, two linear factors over K(x) (P and P+T₂), DivisionPoints 2; planted sign errors in the b₆U, b₄U², b₈ terms — each
detected on at least one positive control (x(T) = 0 on this model, so the b₆U and b₄U² plants are invisible at U = x(T) and are caught at x(S): E-R11-7, the first run's
single plant at x(T) was a vacuous control); wrong-target F_{2T}(x(S)) ≠ 0, F_{2S}(x(T)) ≠ 0.
Not claimed here: d = 1 at the generic weight (needs the specialisation lemma — a half-section over k̄(x) at the generic weight specialises to (1,3,7) along the DVR chain of
Theorem D2-ρ(iii), constant field extended; NS specialisation injective (van Luijk 2004 Prop. 6.2), Triv → Triv (2I₈ + 8I₁ at both), T, S_a, T₂ → T, S_a, T₂ — to be written
as Lemma D-sat-spec before any generic statement); N = NS(X̃_η̄); T(X̃_η̄) ≅ U(2)². Status: **[MC×2]** from r12 — Magma leg (ECF criterion) + Sage leg `en_r11_sat_quartic_sage_v3.sage` (from-scratch model by the completion of the square of
en_r4_shioda_sage.sage, j-invariant equal to Magma's E exactly (E-R12-3); criterion = Hensel lifting + Padé reconstruction with the divisibility degree bounds, E-R12-2;
ECF in Sage only on quadratic factors, it hangs on quartics), identical on every model-independent quantity: factor patterns [2,2]/[4], ECF (2,1,1) on the quadratics,
0 roots in K̄(x) for all six targets, division_points 0, verdict NONE; controls 2T/2S (2 linear, 2 lifts, 2 division points), three plants (detected on both controls on the Sage
model, where x(T) ≠ 0), wrong target, SELFCTRL c1/c2/c3. The generic statement is Theorem D-sat (ledger/SATURATION_R11.md, r12 addendum, Lemma D-sat-spec).
Files: en_r11_sat_quartic_v3.m (A9 md5 3424fb1b14fe2d96aafe84303afcafbb), en_r11_sat_quartic_v3.log (A9 md5 9b49fb1481dbef475f062e983cb11349, 5.1 s); en_r11_sat_quartic_sage_v3.sage / .log (logos, ~9 min); MD5S.txt. Anchors: ledger/CLAIMS_R11.yaml (26 SAT_* claims, Magma), ledger/CLAIMS_R12.yaml (SATSG_* claims, Sage).
Versions: v1 (12:18, verdict identical) had no self-control for the constant-extension branch of HalfSectionTest — the six targets and the two positive controls exercise
only the K(x)-linear branch and the non-split branch; v2 adds SELFCTRL (c1) two quadratics splitting only over a quadratic constant extension → nlin 0, nsplit 2, <2,2,0>;
(c2) a non-split quadratic → nsplit 0, <2,1,1>; (c3) a mixed product → nlin 1, nsplit 2 (all true); v3 = v2 with Sprint on sequence prints so that every anchor line is one
line (bare sequence prints wrap, OPERATIONS §3 (b)). v1/v2 scripts and logs in exploration/r11_sat/ (E-R11-7).
Re-read remark (r11): the six-candidate list uses torsion = Z/2 over K̄(x) at (1,3,7), not only over K(x): at (1,3,7) the fibres are 2I₈ + 8I₁ (fidelity line), so the height-formula
argument of Corollary D1-geom applies verbatim to this fibre and gives J(K̄(x))_tors = Z/2 (the log tests Z/2 over K(x) only).

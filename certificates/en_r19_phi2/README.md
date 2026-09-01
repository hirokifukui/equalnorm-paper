# en_r19_phi2 — the Φ₂ Hecke pullback to the weight plane (GPT R18 Q68, items 57–63) [MC×2]
**Statement (both legs, chart w₁ = 1, verified identical by `en_r19_phi2_cmp`):** with j₁ = j(α_λ), j₂ = j(β_λ) the Legendre
j-invariants of Prop. K3 / Theorem M2, the numerator of Φ₂(j₁, j₂) ∈ Q(w₀, w₂) has total degree 18 and factors, with multiplicity
one each, into three conics and three absolutely irreducible quartics; no diagonal divisor (walls 𝒟, L₀₁, L₀₂, L₁₂, conic sum,
coordinate lines) divides it.
**Homogenised (Sage orbits leg):** the three conics form ONE S₃-orbit — the orbit of **{W₁² = 16 W₀W₂}**, i.e. {W_i² = 16 W_jW_k};
the three quartics form ONE S₃-orbit of absolutely irreducible quartics (QQbar factorisation, mult 1). Total degree 3·2 + 3·4 = 18.
**Fidelity gates:** Φ₂ symmetry; numeric |Φ₂(j(τ), j(2τ))| < 10⁻³⁰·scale (Sage) and the exact rational 2-isogeny pairs
Φ₂(1728, 287496) = 0, Φ₂(0, 54000) = 0 (Magma); the (j₁−j₂)² formula of Prop. K3(b) re-verified on the chart (Sage); the
S↦X+Y, P↦XY rewrite verified exactly (both legs); symmetry of j₁+j₂, j₁j₂ (z-coefficient = 0, both legs).
**Legs:** `en_r19_phi2_pilot.sage` + `en_r19_phi2_orbits.sage` (Sage 10.8, logos, run_sage detached; logs verbatim) —
`en_r19_phi2.m` (Magma V2.29-7, A9, from-scratch reimplementation: quotient-ring symmetric functions, no shared code;
~/magma/logs/en_r19_phi2.log md5 9673f9fe166e0487bb93628d76838cd1, scp verbatim) — `en_r19_phi2_cmp.sage` (primitive-normal-form
set equality of the two factor lists: True).
**Status:** finding recorded in `ledger/HECKE_PHI2_R19.md`; candidate theorem (M4 candidate) NOT in the r19 manuscript —
r19 is the submission-repair round (GPT item 64). One-round STOP rule (item 63) satisfied: the pilot closed in one round.

**r21 note (GPT R20 items 19-26, tag taxonomy).** The [MCx2] of this certificate is the pullback factorisation and the
S3-orbit structure over Q (Magma + Sage exact, factor sets equal). Absolute irreducibility of the three quartics was carried
in r19-r20 by the Sage QQbar leg alone; the Magma second leg is `en_r21_phi2_absirr` (IsAbsolutelyIrreducible on all six
components, planted Q-irreducible/absolutely-reducible controls, homogenisation round trip, coordinate-line coprimality),
so absolute irreducibility is [MCx2] across legs since r21. Per-claim tags: ledger/CLAIMS_R20.yaml (r21 taxonomy) and
ledger/CLAIMS_R21.yaml.

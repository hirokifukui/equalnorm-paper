# en_r4_p13_good_reduction — X_(1,3,7) has the same singularity data mod 13 as in characteristic 0 (GPT R3 items 60–62; r4, A9 Magma V2.29-7)
Script: en_r4_p13_good_reduction.m (ASCII). Anchor EN-R4-GR, predicate lines. Side by side over Q(i) ("char0") and GF(13) ("char13", i = 5):
1. Branch curves D_± = Q ± 2P (bidegree (2,2) in P¹×P¹): affine singular locus empty (dimension −1), singular points on the three boundary charts
   empty, D_± irreducible, D_+ ∩ D_- zero-dimensional of length 8 = 4 tacnodes × 2 (the full intersection number (2,2)·(2,2) = 8, so nothing at
   infinity), and at each of (±i, ±i): both curves smooth, common tangent, intersection multiplicity 2 — the tacnode of the pair. Identical in both
   characteristics. Hence the double cover X_λ has exactly four A₃ points in both characteristics, at the same points, with the same local type.
2. Base-x elliptic fibration (relative Jacobian via EllipticCurve(HyperellipticCurve, O)): KodairaSymbols 2I₈ + 8I₁ in both characteristics, I₈ at
   x = ±i (mod 13: x = 5, 8), I₈ split in both; Σ_v deg(v)·v(Δ) = 24 (χ = 2) in both. (The I₁ places are non-split over Q(i) and split over GF(13);
   irrelevant for the fibre types.)
Use: with these two predicates the relative minimal model of X̃_(1,3,7) over Z_(13) is a smooth proper K3 scheme (simultaneous resolution of the four
A₃ points / uniform minimal resolution of the Weierstrass model with unchanged Kodaira types) — Lemma D2-GR in core/CORE_D2_contact_section.md,
which is the "good reduction" step of Theorem D2-ρ(ii). The reference for the resolution statement is cited in the text; this certificate supplies
only the machine predicates (singularity data unchanged mod 13).

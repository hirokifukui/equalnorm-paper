# en_r14_lattice_forms — invariants of the candidate lattices NS ≅ U ⊕ E₈(−1) ⊕ D₄(−1)² and T ≅ U(2) ⊕ U(2) (r14, 2026-08-27, [MC×2]: Sage 10.8 on logos + Magma V2.29-7 on A9, both written from scratch by claude.ai)
Purpose: the machine inputs of Theorem NS–T (ledger/GR_PHASE_MINUS1.md §9, ledger/SATURATION_R11.md r14 addendum; GPT R13 §10.1, items 13–22, 25–32): for each candidate
lattice, rank, evenness, signature (symmetric Gaussian elimination over Q — no floating point), determinant, Smith invariants of the Gram matrix, ℓ (number of nontrivial
invariants), 2-elementarity, the q-values of the discriminant form on all 16 classes (classes enumerated from the Smith normal form: dual lattice = Zⁿ·Q·D⁻¹·P), δ, the
number of isotropic classes, and an explicit hyperbolic basis of the discriminant form (pairing matrix u(2) ⊕ u(2), q = 0 on all four, spanning the 16 classes); the
identity −u(2) ⊕ u(2) = u(2) ⊕ u(2) classwise; the equality of the value multisets of −q_NS and q_T; and the seven existence conditions of the 2-elementary classification
(Dolgachev Thm 1.5.2 = (D4), evaluated programmatically) for (t₊,t₋,ℓ,δ) = (1,17,4,0) and (2,2,4,0), with indefiniteness.
Predicates (all true in both logs): NS_cand: rank 18, even, sig (1,17), det −16, Smith (2,2,2,2), ℓ = 4, δ = 0, 10 isotropic of 16, hyperbolic basis found.
T_cand: rank 4, even, sig (2,2), det 16, Smith (2,2,2,2), ℓ = 4, δ = 0, 10 isotropic of 16, hyperbolic basis found. −q_T = q_T classwise. (D4) 1)–7) all true for both.
Negative controls (both legs): NC1 = U ⊕ E₈(−1) ⊕ A₁(−1)⁴ (same det −16 and ℓ = 4, but q-values {0, ½, 1, 3/2} ⇒ δ = 1: the δ predicate fails); NC2 = U(2) ⊕ U (ℓ = 2: the ℓ predicate
fails); NC3 = U ⊕ E₈(−1) ⊕ D₄(+1)² (signature (9,9): the signature predicate fails). SELFCTRL (Sage): IntegralLattice signature_pair / discriminant_group invariants / determinant
and the discriminant_group q-values agree with the hand computation.
Anchors: EN-R14-LF (Sage, 52 true, 0 false) / EN-R14-LFM (Magma, 50 true, 0 false); log tail "EN-R14-LF DONE" / "R14 EN-R14-LFM DONE".
What this does NOT prove: that NS(X̃_η̄) or T(X̃_η̄) is isometric to the candidate — that is (D4) (external, read verbatim from Dolgachev) applied to the invariants certified by
Theorem D-sat (en_r10_torsion_glue [MC×2]) — nor anything about the primitive embedding (en_r14_embedding_surj). Isotropic counts (10 of 16) are recorded as a consistency
predicate against en_r10_torsion_glue (same count for N₀), not as the classification argument.
History: Sage v1 first run failed on Rational % 2 for half-integers and on IntegralLattice.det (the method is determinant); Magma v1 first runs failed on DiagonalJoin of a sequence of
matrices of different sizes (tuple + pairwise join used instead) and on two expected-value typos of mine in the negative-control rows (NC1 isotropic count is 2, not 8; NC3 det is
−16, not 16) and on a multi-line print of the pairing matrix (flattened). The final scripts/logs are the ones here; earlier logs were overwritten (no mathematical content changed).

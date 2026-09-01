# en_r18_m2_degree — Theorem M2 degree count: U → Sym²A¹_j has degree 36, U/S₃ → Sym²A¹_j degree 6 [MC×2] (r18, 2026-08-27; GPT R17 items 42–44)
Status tag: **[MC×2]** — Magma A9 `en_r18_m2_degree_v2.m` (generic point over Q(s₁, s₂)) + Sage logos `en_r18_m2_degree_sage_pts.sage` (independent, Singular; at three rational points (s₁, s₂), exact: length 36, reduced, misses the transposition fixed loci, 3/3). A Sage run at the generic point over Q(s₁, s₂) did not finish in the session and was stopped (`exploration/r18_en_r18_m2_degree/*_generic_unfinished.*`).
In the chart w₁ = 1 of U = {w₀w₁w₂ ≠ 0}, the fibre of [w] ↦ (j₁ + j₂, j₁j₂) over a generic (s₁, s₂) (rational function field Q(s₁, s₂)), saturated by w₀w₂ and the
denominators, has dimension 0 and length **36** and is **reduced** (radical = ideal); it misses the fixed loci x₀ = x₂, x₂ = 1, x₀ = 1 of the three transpositions,
so the diagonal S₃ acts freely on it and the induced map U/S₃ → Sym²A¹_j has degree 36/6 = 6. (v1 used `Degree` on a non-homogeneous ideal and errored —
`exploration/r18_en_r18_m2_degree/`; v2 uses `QuotientDimension`.) The map is a degree-6 cover forgetting the level-2 structure, NOT a birational map to Sym²X(1) (GPT R17 item 46).
Anchors: `EN-R18-M2D fibre over generic`, `EN-R18-M2D generic fibre is reduced`, `EN-R18-M2D VERDICT`, `EN-R18-M2DP (s1, s2) = …`, `EN-R18-M2DP VERDICT`.
Provenance: A9 `~/magma/{jobs,logs}` (md5 identical), logos `~/sage_jobs`.

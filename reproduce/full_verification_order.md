# Full verification order (Magma + Sage legs; dependency order of the proof chain)

| step | certificates (short name -> directory in `claims/CERTIFICATE_NAMES.yaml`) | theorem |
|---|---|---|
| 1 | A-1, A-2, A-3 | Theorem A (branch geometry) |
| 2 | CS-1, D1-1, D1-2, D1-3 | Theorems D1, D2-CS(i) |
| 3 | H-1 | Lemma D2-Sh, Theorem D2-CS(iv) |
| 4 | GR-1 .. GR-6, C-1 | Lemma D2-GR', D2-glue, D2-crep (p = 13 model) |
| 5 | WS-1 .. WS-4 | Lemma D2-ord, D2-spec, Theorem D2-rho(iii) |
| 6 | SAT-1, L-1, L-2 | Proposition D-sat-0, Theorem D-sat, Theorem NS-T |
| 7 | K-1, K-2, K-3 | Theorem K4, Lemma K2-isog, Proposition K3 |
| 8 | the moduli certificates named in `claims/THEOREM_MAP_FULL.tex` (M1-M4) | Theorems M1-M4 |

Each certificate README gives the command line, the expected anchored lines and the runtime. Sage legs are
`sage <file>.sage`; Magma legs are `magma <file>.m` (ASCII scripts; `SetColumns(0)` is set inside).

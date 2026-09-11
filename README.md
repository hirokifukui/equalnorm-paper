# Weighted equal-norm K3 surfaces — verification artifact

Reviewer-facing artifact for the manuscript *Weighted equal-norm K3 surfaces: multiquadratic reconstruction,
a Nikulin tower, and a level-2 product-Kummer moduli cover* (H. Fukui). The manuscript in this archive is the journal-submission build (amsart); its mathematical content is identical to the public preprint (Zenodo 10.5281/zenodo.22223652), which differs only in document class and front matter.

This archive contains the manuscript (PDF and sources), the proof dossier and blueprint (PDF), the Lean project,
every certificate the theorems depend on, the claim ledgers and the checkers. The development history (review
rounds, errata ledgers, historical claim files) is not part of this archive and is not needed to verify the paper.

## Layout

```
README.md                 this file
CITATION.cff              how to cite (version-specific DOI filled at release)
LICENSES/                 code: MIT; text and proof dossier: CC BY 4.0 (see LICENSES/README.md)
REPRODUCE.md              how to re-run the checks (fast and full)
ENVIRONMENT.md            software versions and pins used for every certificate
manuscript/               manuscript_submission.pdf, LaTeX sources (amsart) and the build log (with the PDF sha256)
dossier/                  proof_dossier.pdf (theorem-to-artifact dossier) and blueprint.pdf (dependency graph)
lean/                     standalone Lake project (lakefile.lean, lean-toolchain, lake-manifest.json; mathlib pin d568c8c)
certificates/<name>/      one directory per certificate: script, full log, README (predicate, software, node), MD5S.txt
claims/CERTIFICATE_NAMES.yaml   short names used in the paper (Certificate A-1, GR-2, ...) -> certificate directory
claims/CLAIMS_SUBMISSION.yaml   the submission claim scope: every certificate line the theorems depend on, with role
claims/CLAIMS_RELEASE.yaml      per-claim two-leg status (leg1/leg2 log lines) for the [MCx2] claims
claims/PROOF_COVERAGE_MANIFEST.yaml   which theorem environments have an inline proof / a proof architecture
claims/STATEMENT_FINGERPRINTS.yaml    hashes of every theorem statement (TeX and source draft)
claims/THEOREM_MAP_FULL.tex, theorem_map.csv   theorem-to-artifact map (one row per statement)
checkers/                 the anchor checker and the certificate checker (Python 3, PyYAML only)
reproduce/                fast_verify.sh (minutes) and full_verification_order.md (hours, Magma licence needed)
MANIFEST.sha256           sha256 of every file in this archive
```

## What is verified by what

* **Lean 4** (kernel): the polynomial identities listed in Section 8 of the paper; `lean/` with `#print axioms`
  outputs (`[propext, Quot.sound]`).
* **Magma V2.29-7 and Sage 10.8** (exact computations): every certificate is an exact symbolic or exact-arithmetic
  computation whose load-bearing lines are *anchored*: `claims/*.yaml` names the log line, and
  `checkers/anchor_check.py` verifies that the line is present, byte for byte, in the deposited log. Claims tagged
  `MCx2` have two independent implementations (Magma and a from-scratch Sage implementation, or an independent
  checker); the second log line is recorded in `claims/CLAIMS_RELEASE.yaml`.
* **Negative controls**: every gate and most certificates carry planted controls that must fail; they are listed
  in the certificate READMEs and in `claims/CLAIMS_SUBMISSION.yaml` (role `control`).

## Fast verification (no Magma needed)

```
bash reproduce/fast_verify.sh
```
re-runs the anchor checker on the submission claim scope, the certificate checker (README + MD5S of every
certificate directory), and, when `lake` is on the path, the Lean kernel check. When `lake` is absent the script
reports `FAST_VERIFY PASS_WITH_LEAN_SKIPPED`, never a bare PASS. See `REPRODUCE.md`.

## Contact

H. Fukui — see the manuscript front matter for the address and email.

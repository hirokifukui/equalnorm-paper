# Reproducing the verification

## 1. Fast verification (minutes; Python 3.10+ and PyYAML; optional: Lean 4 via elan)

```
bash reproduce/fast_verify.sh
```
Steps, each printing PASS/FAIL:
1. `checkers/anchor_check.py` on `claims/CLAIMS_SUBMISSION.yaml`-scoped claim files: every anchored predicate line
   is present in the deposited log (two lines for `MCx2` claims, leg1 and leg2 from `claims/CLAIMS_RELEASE.yaml`).
2. `checkers/cert_check.py`: every certificate directory has a README and an `MD5S.txt` that matches its files.
3. `MANIFEST.sha256`: `sha256sum -c MANIFEST.sha256`.
4. If `lake` is available: `cd lean && lake env lean Main/Core/CoreD_identities.lean` and `CoreD2_contact_section.lean`,
   then compare `#print axioms` with the recorded `[propext, Quot.sound]` (mathlib pin in `ENVIRONMENT.md`).

Running the planted negative controls of the checkers: `python3 checkers/anchor_check.py --negctrl`.

## 2. Full verification (hours; Magma licence required for the Magma legs)

The Sage legs re-run with Sage 10.8 (`sage <script>.sage`); the Magma legs require Magma V2.29-7 (`magma <script>.m`).
Every certificate README states the exact command, the expected anchored output lines and the runtime on the
author's nodes. The recommended order is `reproduce/full_verification_order.md` (dependency order of the paper's
proof chain: branch geometry -> Kodaira census -> heights -> p=13 model -> weight-space models -> saturation ->
lattice forms -> Kummer matching -> moduli / Hecke divisors). Re-running a certificate must reproduce its anchored
lines byte for byte; a differing line is a finding to report.

## 3. Containers

Sage/Python/Lean steps can be run in any environment with the versions of `ENVIRONMENT.md`. Magma is licensed
software and cannot be shipped in a container; the Magma legs are verified from the deposited logs and their
anchors, and re-run only where a licence is available.

## Requirements for `fast_verify.sh` (r26)
* Python 3 with **PyYAML** (`pip install pyyaml`); the checkers import `yaml`. Without it step 1 fails and the script reports FAIL.
* Optional: Lean 4 via `elan` (the toolchain in `lean/lean-toolchain`). With `lake` on the path the script runs
  `lake exe cache get` in `lean/` (downloads the prebuilt mathlib for the pinned commit, a few minutes, network needed)
  and then compiles the two source files; the expected `#print axioms` output is `[propext, Quot.sound]` for all ten theorems.
  Without `lake` the final line is `FAST_VERIFY PASS_WITH_LEAN_SKIPPED`, never a bare PASS.
- The Lean step builds in place and creates `lean/.lake/` (mathlib oleans, several GB) inside the copy it runs in; run it on an
  extracted copy of the archive, not on a directory you intend to redistribute, and delete `lean/.lake/` afterwards if space matters.
* This is the reviewer (draft) artifact: it passes fast verification while the release gate of the development
  repository may still list legacy claims pending their second leg; the release artifact is built only when that count is 0.

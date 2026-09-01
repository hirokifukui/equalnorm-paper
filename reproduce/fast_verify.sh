#!/usr/bin/env bash
# fast_verify.sh -- reviewer-facing fast verification (minutes). Run from the artifact root.
set -u; cd "$(dirname "$0")/.."; RC=0
echo "== 1. anchor check (submission claim scope)"
python3 checkers/anchor_check.py claims/CLAIMS_SUBMISSION_FLAT.yaml . || RC=1
echo "== 2. certificate check (README + MD5S of every certificate directory)"
python3 checkers/cert_check.py --root . || RC=1
echo "== 3. manifest"
if command -v sha256sum >/dev/null; then sha256sum -c MANIFEST.sha256 --quiet && echo "MANIFEST OK" || RC=1; else shasum -a 256 -c MANIFEST.sha256 >/dev/null && echo "MANIFEST OK" || RC=1; fi
echo "== 4. Lean kernel (optional)"
LEAN=skipped
if [ ! -f lean/lakefile.lean ]; then echo "lean/lakefile.lean missing: artifact incomplete"; RC=1; LEAN=missing
elif command -v lake >/dev/null; then LEAN=run; (cd lean && lake exe cache get >/dev/null 2>&1; for f in Main/Core/*.lean; do lake env lean "$f" || exit 1; done) || RC=1
else echo "lake not found: Lean step skipped (see ENVIRONMENT.md)"; fi
if [ $RC != 0 ]; then echo "FAST_VERIFY FAIL"; elif [ "$LEAN" = run ]; then echo "FAST_VERIFY PASS"; else echo "FAST_VERIFY PASS_WITH_LEAN_SKIPPED"; fi; exit $RC

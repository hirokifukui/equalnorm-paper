#!/usr/bin/env python3
"""anchor_check.py -- for every claim in a CLAIMS_*.yaml (sections claims and, since r4, pilot): the log exists and contains
the anchor as a line-start verbatim string (trailing whitespace stripped).

Two-leg enforcement (r22, GPT R21 P3 items 21-23 / E-R22-1): any claim tagged MCx2 (or MC×2) MUST carry leg2_log and
leg2_anchor, and BOTH legs are checked against their logs. A single-leg MCx2 claim FAILS. This makes MC×2 a gate-guaranteed
property, not a hand label: deleting the second-leg line from its log now fails this check (the reviewer's R21 negative
control -- deleting the Sage-side lines -- passed the pre-r22 checker; it cannot pass this one).

Compound claims (r23, GPT R22 items 9-10 / ERRATA_R23 E-R23-4): a claim whose statement quantifies over several objects
may carry `anchors:` (a list) instead of `anchor:`, and `leg2_anchors:` instead of `leg2_anchor:`. EVERY listed anchor
must be found, so deleting any one sub-anchor line fails the check. A representative anchor no longer certifies a
quantifier.

Usage: anchor_check.py CLAIMS.yaml [root] [--negcheck] [--selftest-mcx2] [--selftest-compound]
  --negcheck        inject a fake claim with a nonexistent anchor; the run must FAIL (planted control, pre-existing).
  --selftest-mcx2   planted negative controls for the two-leg schema; exits 0 iff ALL three violations are caught:
                    (a) an MCx2 claim missing leg2 fields -> FAIL; (b) an MCx2 claim whose leg2_anchor line has been
                    deleted from a temp copy of the leg2 log -> FAIL; (c) a well-formed two-leg MCx2 claim -> PASS.
  --selftest-compound  planted negative control for the list schema: for a claim carrying `anchors:` with at least two
                    entries, deleting ONE of them from a temp copy of the log must FAIL, and the intact claim must PASS.
Exit 0 iff all pass."""
import sys, os, tempfile, yaml

def is_mcx2(c):
    t = str(c.get('tag', ''))
    return 'x2' in t.lower() or '×2' in t

def anchors_of(c, key='anchor'):
    """Return the list of anchors for `key` ('anchor' or 'leg2_anchor'). A claim may use the
    singular scalar form or the plural list form; the list form requires ALL entries."""
    plural = key + 's'
    if c.get(plural) is not None:
        v = c[plural]
        if not isinstance(v, list) or not v:
            raise SystemExit('SCHEMA FAIL %s: %s must be a non-empty list' % (c.get('id'), plural))
        if c.get(key) is not None:
            raise SystemExit('SCHEMA FAIL %s: give %s or %s, not both' % (c.get('id'), key, plural))
        return list(v)
    if c.get(key) is not None:
        return [c[key]]
    return []

def check_leg(root, cid, log, anchor, label=''):
    p = os.path.join(root, log)
    if not os.path.exists(p):
        print('FAIL', cid, label, 'missing log', log); return False
    ok = any(line.rstrip().startswith(anchor) for line in open(p, encoding='utf-8', errors='replace'))
    print(('PASS' if ok else 'FAIL'), cid, label, '|', anchor, '|', log)
    return ok

def run_claims(claims, root):
    fails = 0
    for c in claims:
        a1 = anchors_of(c, 'anchor')
        if not a1:
            print('FAIL', c['id'], 'no anchor/anchors'); fails += 1
        for k, anc in enumerate(a1):
            lab = '[leg1]' if is_mcx2(c) else ''
            if len(a1) > 1: lab = (lab + '[%d/%d]' % (k + 1, len(a1))).strip()
            if not check_leg(root, c['id'], c['log'], anc, lab):
                fails += 1
        if is_mcx2(c):
            a2 = anchors_of(c, 'leg2_anchor')
            if not c.get('leg2_log') or not a2:
                print('FAIL', c['id'], '[leg2] MCx2 without leg2_log/leg2_anchor (single-leg MCx2 forbidden, r22 schema)')
                fails += 1
            else:
                for k, anc in enumerate(a2):
                    lab = '[leg2]' if len(a2) == 1 else '[leg2][%d/%d]' % (k + 1, len(a2))
                    if not check_leg(root, c['id'], c['leg2_log'], anc, lab):
                        fails += 1
    return fails

def selftest_compound(claims, root):
    """r23: deleting ONE sub-anchor of a multi-anchor claim must FAIL."""
    cand = [c for c in claims if len(anchors_of(c, 'anchor')) >= 2]
    if not cand:
        print('SELFTEST-COMPOUND FAIL: no claim with two or more anchors to test against'); return 1
    r = cand[0]
    ancs = anchors_of(r, 'anchor')
    src = os.path.join(root, r['log'])
    kept = [l for l in open(src, encoding='utf-8', errors='replace') if not l.rstrip().startswith(ancs[0])]
    td = tempfile.mkdtemp(prefix='anchor_compound_')
    tmplog = os.path.join(td, 'subanchor_stripped.log')
    open(tmplog, 'w', encoding='utf-8').write(''.join(kept))
    bad = {k: v for k, v in r.items() if k != 'leg2_log'}
    bad = {**bad, 'id': r['id'] + '_SELFTEST_SUBANCHOR', 'log': os.path.relpath(tmplog, root), 'tag': 'MC'}
    bad.pop('leg2_anchor', None); bad.pop('leg2_anchors', None)
    caught = run_claims([bad], root) > 0
    ok = run_claims([r], root) == 0
    verdict = caught and ok
    print('SELFTEST-COMPOUND', ('PASS' if verdict else 'FAIL'),
          '(target %s, %d anchors; one-sub-anchor deletion caught: %s; intact claim passes: %s)'
          % (r['id'], len(ancs), caught, ok))
    return 0 if verdict else 1

def selftest_leg2_compound(root):
    """r25 (GPT R24 Q91, E-R25-5): a synthetic MCx2 claim with anchors (2) and leg2_anchors (2) on two temp logs.
    Controls: intact -> PASS; one leg2 sub-anchor line deleted from the second log -> FAIL; second log deleted -> FAIL."""
    td = tempfile.mkdtemp(prefix='anchor_leg2_compound_')
    l1 = os.path.join(td, 'leg1.log'); l2 = os.path.join(td, 'leg2.log')
    open(l1, 'w').write('SYN-L1 predicate P: true\nSYN-L1 predicate Q: true\nSYN-L1 DONE\n')
    open(l2, 'w').write('SYN-L2 predicate P (sage): True\nSYN-L2 predicate Q (sage): True\nSYN-L2 DONE\n')
    c = {'id': 'SYNTHETIC_LEG2_COMPOUND', 'tag': 'MCx2', 'statement': 'synthetic fixture for the compound second-leg control',
         'log': os.path.relpath(l1, root), 'anchors': ['SYN-L1 predicate P: true', 'SYN-L1 predicate Q: true'],
         'leg2_log': os.path.relpath(l2, root), 'leg2_anchors': ['SYN-L2 predicate P (sage): True', 'SYN-L2 predicate Q (sage): True']}
    ok_intact = run_claims([c], root) == 0
    open(l2, 'w').write('SYN-L2 predicate P (sage): True\nSYN-L2 DONE\n')
    caught_sub = run_claims([c], root) > 0
    os.remove(l2)
    caught_log = run_claims([c], root) > 0
    verdict = ok_intact and caught_sub and caught_log
    print('SELFTEST-LEG2-COMPOUND', 'PASS' if verdict else 'FAIL',
          '(intact passes: %s; one leg2 sub-anchor deleted caught: %s; leg2 log deleted caught: %s)' % (ok_intact, caught_sub, caught_log))
    return 0 if verdict else 1

def selftest_mcx2(claims, root):
    real = [c for c in claims if is_mcx2(c) and c.get('leg2_log') and c.get('leg2_anchor')]
    if not real:
        print('SELFTEST-MCX2 FAIL: no well-formed two-leg MCx2 claim to test against'); return 1
    r = real[0]
    # (a) missing-leg2 violation must be caught
    bad_a = dict(r); bad_a.pop('leg2_log'); bad_a.pop('leg2_anchor'); bad_a = {**bad_a, 'id': r['id'] + '_SELFTEST_NOLEG2'}
    caught_a = run_claims([bad_a], root) > 0
    # (b) leg2-anchor-line-deleted violation must be caught (temp copy of the log; the real log is untouched)
    src = os.path.join(root, r['leg2_log'])
    kept = [l for l in open(src, encoding='utf-8', errors='replace') if not l.rstrip().startswith(r['leg2_anchor'])]
    td = tempfile.mkdtemp(prefix='anchor_selftest_')
    tmplog = os.path.join(td, 'leg2_stripped.log')
    open(tmplog, 'w', encoding='utf-8').write(''.join(kept))
    bad_b = {**r, 'id': r['id'] + '_SELFTEST_STRIPPED', 'leg2_log': os.path.relpath(tmplog, root)}
    caught_b = run_claims([bad_b], root) > 0
    # (c) the well-formed claim itself must pass
    ok_c = run_claims([r], root) == 0
    verdict = caught_a and caught_b and ok_c
    print('SELFTEST-MCX2', 'PASS (planted no-leg2 caught: %s, planted stripped-leg2-log caught: %s, well-formed passes: %s)'
          % (caught_a, caught_b, ok_c) if verdict else 'FAIL (no-leg2 caught: %s, stripped caught: %s, well-formed: %s)'
          % (caught_a, caught_b, ok_c))
    return 0 if verdict else 1

fn = sys.argv[1]; root = sys.argv[2] if len(sys.argv) > 2 and not sys.argv[2].startswith('--') else os.path.dirname(os.path.abspath(fn))
d = yaml.safe_load(open(fn))
claims = d['claims'] + d.get('pilot', [])
if '--selftest-mcx2' in sys.argv:
    sys.exit(selftest_mcx2(claims, root))
if '--selftest-compound' in sys.argv:
    sys.exit(selftest_compound(claims, root) or selftest_leg2_compound(root))
if '--selftest-leg2-compound' in sys.argv:
    sys.exit(selftest_leg2_compound(root))
if '--negcheck' in sys.argv:
    claims = claims + [{'id': 'NEGCTRL', 'anchor': 'THIS ANCHOR DOES NOT EXIST', 'log': d['claims'][0]['log']}]
fails = run_claims(claims, root)
print('ANCHOR CHECK', 'PASS' if fails == 0 else 'FAIL (%d)' % fails)
sys.exit(1 if fails else 0)

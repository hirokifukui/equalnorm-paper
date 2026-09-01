#!/usr/bin/env python3
"""pnf_hashes.py -- canonical SHA-256 of the six PNF factor polynomials of en_r21_phi2_absirr
(r22, GPT R21 P2 items 17-20 / E-R22-1 item 23; stdlib only, no Sage/Magma needed).

ENCODING (fixed, item 18): the hashed string for factor <NAME> is the polynomial substring of the log line
  'CANONICAL <NAME> : <poly>'
in en_r21_phi2_absirr_magma.log -- i.e. everything after the first ' : ', with trailing whitespace stripped,
encoded as UTF-8 bytes (the strings are ASCII; Magma print order, primitive normal form: integral, content 1,
positive leading coefficient). No newline is included. hash = hashlib.sha256(poly.encode('utf-8')).hexdigest().

Usage: python3 pnf_hashes.py [--check]
  (no flag)  print 'NAME <64-hex> <poly>' for each factor -- regenerates pnf_hashes.txt content.
  --check    additionally verify against EXPECTED below (the r22-recorded full hashes); nonzero exit on mismatch.
A truncated prefix of these values is a display label only and must never be called a SHA-256 (item 20)."""
import hashlib, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
LOG = os.path.join(HERE, 'en_r21_phi2_absirr_magma.log')
EXPECTED = {  # recorded r22 (2026-08-28) from this log; frozen
    'C0': '3c445f2111343b19f6a1f15d0d1cef031eae8cead0df4724f032725e029d9985',
    'C1': '93393355699f9b51f4809b8aa40c68c9b746f485d8a548d710edc271a5b2d9fe',
    'C2': 'b690cd69536faf279021897d86fa5299eb84bd94427f06349ff8c22873a106a0',
    'Q0': '8afa68f6f4c7cb2c7a93dfb71b47b443fb85e80b0243a0ecd3a2423a55c965ae',
    'Q1': '1759ce0f68395b90733eb17d56c704552530c7155f356e7eef377d1880b4cf1e',
    'Q2': '3be3b8cb92c667e5728e83dc4f20c90aff774289c3ef8ae96cede4406f5f8837',
}
rows = []
for line in open(LOG, encoding='utf-8'):
    m = re.match(r'^CANONICAL (C0|C1|C2|Q0|Q1|Q2) : (.+?)\s*$', line)
    if m:
        rows.append((m.group(1), hashlib.sha256(m.group(2).encode('utf-8')).hexdigest(), m.group(2)))
assert len(rows) == 6, 'expected exactly 6 CANONICAL factor lines, found %d' % len(rows)
fails = 0
for name, h, poly in rows:
    print(name, h, poly)
    if '--check' in sys.argv and EXPECTED:
        if EXPECTED.get(name) != h: print('FAIL', name, 'hash != recorded'); fails += 1
if '--check' in sys.argv:
    print('PNF_HASH_CHECK', 'PASS' if fails == 0 and EXPECTED else ('FAIL(%d)' % fails if EXPECTED else 'NO-EXPECTED'))
    sys.exit(1 if (fails or not EXPECTED) else 0)

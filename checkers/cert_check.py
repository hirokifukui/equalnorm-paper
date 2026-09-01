#!/usr/bin/env python3
"""cert_check.py (artifact edition): every certificates/<name>/ has README.md and MD5S.txt and MD5S matches the files."""
import os, sys, hashlib
root = sys.argv[sys.argv.index('--root') + 1] if '--root' in sys.argv else os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
bad = 0; n = 0
for c in sorted(os.listdir(os.path.join(root, 'certificates'))):
    d = os.path.join(root, 'certificates', c); n += 1
    if not os.path.isfile(os.path.join(d, 'README.md')): print('FAIL', c, 'no README.md'); bad += 1
    m = os.path.join(d, 'MD5S.txt')
    if not os.path.isfile(m): print('FAIL', c, 'no MD5S.txt'); bad += 1; continue
    for line in open(m):
        if line.lstrip().startswith('#'): continue   # comment lines of MD5S.txt (r25 fast_verify caught the first parser on them)
        parts = line.split()
        if len(parts) < 2: continue
        h, f = parts[0], os.path.basename(parts[-1])   # some MD5S list dir-prefixed names
        p = os.path.join(d, f)
        if not os.path.isfile(p) or hashlib.md5(open(p, 'rb').read()).hexdigest() != h: print('FAIL', c, f, 'md5 mismatch or missing'); bad += 1
print('CERT_CHECK %s (%d certificates)' % ('PASS' if bad == 0 else 'FAIL', n)); sys.exit(0 if bad == 0 else 1)

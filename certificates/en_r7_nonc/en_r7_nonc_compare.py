# en_r7_nonc_compare.py -- Magma leg vs Sage leg, per chain: the tuples (section, stage, U, W, kind, verdict, nonregular components) are extracted
# from the non-containment lines of both logs, normalised (true/True, list spacing), sorted and diffed; output = en_r7_nonc_compare.log.
# v2: the kind field 'untouched(stage j)' contains a space; the first regex (\S+) matched only the 28 sibling lines (caught by the count == 140 check).
import re, hashlib
chains = [('gr', 'en_r7_nonc_gr.log', 'en_r7_nonc_gr_sage.log'), ('ws_curve', 'en_r7_nonc_ws_curve.log', 'en_r7_nonc_ws_curve_sage.log'),
          ('ws_weight2', 'en_r7_nonc_ws_weight2.log', 'en_r7_nonc_ws_weight2_sage.log')]
RX = re.compile(r'section (-?1)\s+stage (\d)\s+non-containment (\S+) -> (\S+)\s+(sibling|untouched\(stage \d\))\s+tau not regular at c_U \(centre not in the chart\): (\w+)\s+nonregular components (.*)$')
def tuples(path):
    T = []
    for l in open(path):
        m = RX.search(l.strip())
        if m:
            T.append((m.group(1), m.group(2), m.group(3), m.group(4), m.group(5), m.group(6).lower(), ','.join(re.findall(r'\d', m.group(7)))))
    return sorted(T)
out = ["# en_r7_nonc_compare.log -- produced by en_r7_nonc_compare.py (see its header)", ""]
allok = True
for name, ml, sl in chains:
    A = tuples(ml); B = tuples(sl)
    same = (A == B); cnt = (len(A) == 140 and len(B) == 140); allok = allok and same and cnt
    h = hashlib.md5(('\n'.join('|'.join(t) for t in A)).encode()).hexdigest()
    sib = sum(1 for t in A if t[4] == 'sibling'); unt = len(A) - sib
    out.append(f"EN-R7-NC-CMP chain {name}  magma tuples {len(A)}  sage tuples {len(B)}  sorted tuple lists identical (verdict and nonregular components): {str(same).lower()}  md5 {h}  count == 140 both: {str(cnt).lower()}  sibling {sib}  untouched {unt}")
    out.append(f"EN-R7-NC-CMP chain {name}  all verdicts true in both legs: {str(all(t[5] == 'true' for t in A) and all(t[5] == 'true' for t in B)).lower()}")
out.append(f"EN-R7-NC-CMP ALL THREE CHAINS IDENTICAL IN BOTH LEGS: {str(allok).lower()}")
open('en_r7_nonc_compare.log', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))

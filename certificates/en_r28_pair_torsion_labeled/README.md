# en_r28_pair_torsion_labeled — labelled re-run of en_r3_pair_torsion: one self-labelled line per pair component × fibre and per wall (A9 Magma V2.29-7, 2026-08-31, r28; GPT R27 Q100 / E-R28-3).
Mathematics identical to `en_r3_pair_torsion` (r3): (A) at the pair components (3,1,+1) and (3,1,−1), fibres x0 = 2, 3, 5 are good, T has order 4,
E_{x0}(Q(i))_tors = Z/4 at x0 = 2 and 5 (Z/8 at x0 = 3, torsion grows there, not used); (B) at the wall representatives (1,2,3), (2,1,3), (1,2,−3) over
Q(i)(x) the contact section S = (1/x, (x²+1)(λ0+λ1)(x²−1)/x²) is on the curve, k(S − T) = O exactly for k = 4 (not 1, 2, 3), and 2T ≠ O, 4T ≠ O;
(C) negative control: at the non-wall weight (1,3,7) the a = 0 point t = 1/x is not on the curve.
What changed: every result line begins with its own object label (`EN-R28-PTL PAIR=(3,1,+1) X0=2 …`, `EN-R28-PTL WALL=(2,1,3) …`), so a claim anchor
is one line that names the object, the fibre and the values together. In `en_r3_pair_torsion` the `x0=` lines of the two components were byte-identical
and were assigned to a component only by the preceding header line and the log order read by hand (GPT R27 §4: not machine-enforced [MC×2]). The
r3 certificate is kept unchanged for the record; the release claims PTSA_* / PTSB_WALL_* point their Magma leg here from r28 on.
Status: [MC×2] with the Sage leg `en_r14_pair_torsion_sage` (whose lines were already self-labelled): every value on every labelled line agrees.
Run: `cd ~/magma && nohup ./magma jobs/en_r28_pair_torsion_labeled.m > logs/en_r28_pair_torsion_labeled.log` on A9Mega (transfer and launch as separate
ssh commands); log md5 85cfd56e44219d36ef174505df85da23, script md5 4c9ff6bc847cea02135659cb57d3503d; base field `QuadraticField(-1)`; 0.34 s.

# en_r23_absirr_map — [MC] component-level correspondence between the two absolute-irreducibility legs

Round 23 (2026-08-29). Purpose: GPT R22 items 7–8 ask for the universally quantified absolute-irreducibility
claims to be split into one claim per component. The two legs name the six components of H2bar differently —
the Magma leg by name (C0,C1,C2,Q0,Q1,Q2), the Sage leg by position in a printed list (0..5) — and the naming
is **not** index-aligned. Pairing them by index would have cited the wrong log line for two of the three
quartics, so the pairing is computed here.

Method: both lists are taken verbatim (the six `HOMOG deg` lines of `en_r19_phi2/en_r19_phi2_orbits.log`;
the definitions at lines 60–64 of `en_r21_phi2_absirr/en_r21_phi2_absirr.m`) and compared in primitive normal
form — integral, content 1, positive leading coefficient — the same normalisation the Magma leg's GATE6 uses.

Result: the six Sage normal forms are pairwise distinct and the correspondence is

    C0 = 0    C1 = 2    C2 = 1    Q0 = 3    Q1 = 5    Q2 = 4

Planted controls: the naive index-aligned quartic pairing Qk = index 3+k returns false; a perturbed Q0 matches
no Sage component.

Files: `en_r23_absirr_map.sage` (Sage 10.8, logos), `en_r23_absirr_map.log`.
Claims: `ABSIRR_LEGMAP`, `ABSIRR_LEGMAP_NEGCTRL` in `ledger/CLAIMS_R23.yaml` (compound `anchors:` schema).

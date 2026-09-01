# en_r2_picard_pilot3 — Core D stage 3' pilot, weight (1,3,7) [MC-TEST], A9 Magma, 2026-08-25
Method: N_q = sum over x in P^1(F_q) of the minimal-regular-model fibre count of the Jacobian J (= X over F_p(x0) for p = 1 mod 4 via the section t = i);
good fibre #E_x(F_q); I_n split n q; non-split q+2 (n odd) / 2q+2 (n even); split iff -c6 is a square; infinity handled by x -> 1/y.
Known algebraic classes 17 (F, O, 14 I8-components, T), all F_p-rational (both I8 split at every prime used). Degree-5 residual factor
(t - e p)(t^4 + a t^3 + b t^2 + a p^2 t + p^4); e fixed by N_{p^3}. Scripts: v7 (p = 13,17,29; N1,N2), n3 / n3_13 (N3 at 17, 13), p37, p41.
Results: p=13: e=+1, quartic irreducible (a=12,b=182), rho(X_Fpbar)=18, p*Q(1/p)=64.  p=17: e=+1, quartic = (T+1)^2 (T^2-2/17 T+1) -> rho=20 (jump prime).
p=29: e=+1, irreducible (a=-20,b=1334), rho=18, p*Q(1/p)=64.  p=37: a=0, b=-2*37^2 -> (T^2-1)^2, rho=22 (supersingular).  p=41: e=+1, irreducible (a=12,b=-1722), rho=18, p*Q(1/p)=64.
Conclusion: rho(X_Qbar) in {17,18} for (1,3,7); the Artin-Tate residual quantity p*Q(1/p) equals 64 at all three rank-18 primes, so van Luijk's
discriminant comparison does NOT separate 17 from 18 and the evidence points to generic rho = 18 with an unidentified 18th class.
Caveats (to be closed before any theorem): exact Artin-Tate convention (power of q, sign) to be taken from Elsenhans-Jahnel / Milne verbatim (Phase -1);
fibre-count formulas for non-split fibres were not exercised (all counted fibres were split); Tate conjecture for K3 over finite fields (Charles, Madapusi Pera, Maulik) is the external input.
Section search (en_r2_section_search_p13.log): over F_13(x) sections beyond t = +-i exist: t = +-(x+1)/(x-1), +-(x-1)/(x+1), and two of degree 2;
over F_29(x): t = (6x+1)/(x-6), (-6x+1)/(x+6). Shape: symmetric (1,1)-curves x t - a (x+t) - 1 = 0 with a^2 = 1 (mod 13), a^2 = 7 (mod 29):
candidate reduction of a second section over Qbar(x0) (the 18th class). Symbolic identification = NEXT ACTION.

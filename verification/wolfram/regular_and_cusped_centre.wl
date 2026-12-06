(* Centre of a spherically symmetric slice (Lemma lem:isotropic, Proposition prop:centre).
   - lem:isotropic: an SO(3)-invariant tensor P_mij symmetric in (i,j) vanishes (linear invariance system).
   - prop:centre: in the areal chart R = r with E = r^2 (e0 + e1 r + e2 r^2 + e3 r^3 + e4 r^4), as r -> 0+:
       C6 = P (3 e0 + 4 e1 r + 5 e2 r^2)/12 + O(r^3),
       C7 = al be^2 ga^2 [(2 al^2 + be^2 + ga^2) e1 + (5 al^2 + 2 be^2 + 2 ga^2) e2 r]/30 + O(r^2),
       equal edges: C8 = e1/(45 r) + O(1); with e1 = 0, C8 = -5 e0^2/16 + e2/12 + O(r).
   - examples (Section sec:dust): Garcia-Bellido-Haugbolle void today (cusped centre): e1 = -2.486e-3 Gpc^-3,
     C7 -> -3.315e-4 Gpc^-3 and r C8 -> e1/45 for equal edges (diagnostic, r = 1e-4 Gpc).
   Legacy name in the working tree: LTB/centro/centro_regolare_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

(* ---- lem:isotropic ---- *)
gens = {{{0, 0, 0}, {0, 0, -1}, {0, 1, 0}}, {{0, 0, 1}, {0, 0, 0}, {-1, 0, 0}}, {{0, -1, 0}, {1, 0, 0}, {0, 0, 0}}};
Pt = Table[If[i <= j, p[m, i, j], p[m, j, i]], {m, 3}, {i, 3}, {j, 3}];
act[A_, T_] := Table[Sum[A[[m, l]] T[[l, i, j]] + A[[i, l]] T[[m, l, j]] + A[[j, l]] T[[m, i, l]], {l, 3}], {m, 3}, {i, 3}, {j, 3}];
vars = Union[Cases[Pt, _p, Infinity]];
solIso = Solve[Thread[Flatten[Table[act[A, Pt], {A, gens}]] == 0], vars];
DeguaCheck["centre.isotropic_first_jet_vanishes", "lem:isotropic", "exact", Union[Flatten[vars /. solIso]] === {0}, ""];

(* ---- prop:centre ---- *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "ltb_coefficients_kernel.wl"}]];
eser[x_] := x^2 (e0 + e1 x + e2 x^2 + e3 x^3 + e4 x^4);
sub = {RR -> Function[x, x], EE -> Function[x, Evaluate[eser[x]]]};
c6s = Normal@Series[C6 /. sub, {r, 0, 2}];
c7s = Normal@Series[C7 /. sub, {r, 0, 1}];
c8s = Normal@Series[C8eq /. sub, {r, 0, 1}];
DeguaCheck["centre.c6_series", "prop:centre", "exact", Simplify[c6s - al^2 be^2 ga^2 (3 e0 + 4 e1 r + 5 e2 r^2)/12] === 0, c6s];
DeguaCheck["centre.c7_series", "prop:centre", "exact",
  Simplify[c7s - al be^2 ga^2 ((2 al^2 + be^2 + ga^2) e1 + (5 al^2 + 2 be^2 + 2 ga^2) e2 r)/30] === 0, c7s];
DeguaCheck["centre.c8_cusp_pole", "prop:centre (b)", "exact", Simplify[Coefficient[c8s, r, -1] - e1/45] === 0, Coefficient[c8s, r, -1]];
DeguaCheck["centre.c8_regular_limit", "prop:centre (a)", "exact",
  Simplify[(c8s /. e1 -> 0) - (-5 e0^2/16 + e2/12 + e3 r/5)] === 0, c8s /. e1 -> 0];
DeguaCheck["centre.wrong_c7_limit_rejected", "negative control", "exact",
  Simplify[(c7s /. r -> 0) - al be^2 ga^2 (4 al^2 + 2 be^2 + 2 ga^2) e1/30] =!= 0, ""];

(* ---- GBH void today, cusped centre ---- *)
hconv = 100*1000/299792458*1000;
par = {Hin -> 58/100 hconv, Hout -> 49/100 hconv, OmIn -> 13/100, OmOut -> 1, r0 -> 23/10, dr -> 62/100*23/10};
T[x_] := (1 - Tanh[(x - r0)/(2 dr)])/(1 + Tanh[r0/(2 dr)]);
OmF[x_] := OmOut + (OmIn - OmOut) T[x]; HF[x_] := Hout + (Hin - Hout) T[x];
eG[x_] := HF[x]^2 (1 - OmF[x])/2;
e1G = N[D[eG[x], x] /. x -> 0 /. par, 20];
eGx = Function[x, Evaluate[eG[x] x^2 /. par]];
c7G = (C7 /. {al -> 1, be -> 1, ga -> 1}) /. {RR -> Function[x, x], EE -> eGx};
c8G = C8eq /. {RR -> Function[x, x], EE -> eGx};
c7At = N[c7G /. r -> 1/10000, 20]; rc8At = N[(r c8G) /. r -> 1/10000, 20];
DeguaCheck["gbh.centre_e1", "sec:dust (GBH example)", "diagnostic", Abs[e1G + 0.002486360859] < 10^-11, e1G];
DeguaCheck["gbh.centre_c7_limit", "sec:dust (GBH example)", "diagnostic",
  Abs[c7At - 8 e1G/60] < 10^-6 && Round[10^7 8 e1G/60] == -3315, {c7At, 8 e1G/60}];
DeguaCheck["gbh.centre_rc8_limit", "sec:dust (GBH example)", "diagnostic", Abs[rc8At - e1G/45] < 10^-7, {rc8At, e1G/45}];
DeguaFinish["regular_and_cusped_centre"];

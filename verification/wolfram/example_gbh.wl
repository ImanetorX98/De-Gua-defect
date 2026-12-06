(* Example of Section sec:dust: the tanh void of Garcia-Bellido and Haugbolle (free model, best fit of their Tab. 2),
   on today's comoving slice in the gauge R = r (units Gpc, c = G = 1):
     M = H0^2 Om r^3/2, E = H0^2 (1 - Om) r^2/2, profiles Om(r), H0(r) of their eqs. (40)-(41),
     H_in = 0.58, H_out = 0.49 (in 100 km/s/Mpc), Om_in = 0.13, Om_out = 1, r0 = 2.3 Gpc, Delta r = 0.62 r0.
   Values printed in the paper and checked here:
   - C6 > 0 inside and < 0 outside the sphere R = 4.741 Gpc (zero of Scal), with Scal from the Hamiltonian constraint;
   - DeltaK < 0 with shares 60-73% (density contrast) and 27-40% (3 H_T Sigma) on the sampled range 0.05-6 Gpc;
   - relative defect for equal edges L = 0.1 Gpc at R = 1 Gpc: Delta/D^2 = (4/3)[C6 L^2 + C7 L^3 + (C8 + 4 C6^2/3) L^4]
     with terms 4.06e-5, -6.29e-7, -1.66e-8.
   The R_* = 6.166 Gpc threshold is checked in spherical_slices.wl and the cusp in regular_and_cusped_centre.wl.
   Legacy name in the working tree: LTB/GBH_vuoto_wolfram.wl (the figure and CSV outputs are not reproduced). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "ltb_coefficients_kernel.wl"}]];

hconv = 100*1000/299792458*1000;
par = {Hin -> 58/100 hconv, Hout -> 49/100 hconv, OmIn -> 13/100, OmOut -> 1, r0 -> 23/10, dr -> 62/100*23/10};
T[x_] := (1 - Tanh[(x - r0)/(2 dr)])/(1 + Tanh[r0/(2 dr)]);
OmF[x_] := OmOut + (OmIn - OmOut) T[x]; HF[x_] := Hout + (Hin - Hout) T[x];
EF[x_] := HF[x]^2 (1 - OmF[x]) x^2/2; MF[x_] := HF[x]^2 OmF[x] x^3/2;
sub = {RR -> Function[x, x], EE -> Function[x, Evaluate[EF[x] /. par]]};
c6 = (C6 /. {al -> 1, be -> 1, ga -> 1}) /. sub; c7 = (C7 /. {al -> 1, be -> 1, ga -> 1}) /. sub; c8 = C8eq /. sub;
c6f[x_?NumericQ] := c6 /. r -> x;

(* zero of C6 *)
zero = x /. FindRoot[c6f[x], {x, 4, 55/10}, Method -> "Brent", WorkingPrecision -> 30];
signs = Union[Sign[N[Table[c6f[x], {x, Range[1/20, 47/10, 1/20]}]]]] === {1} &&
   Union[Sign[N[Table[c6f[x], {x, Range[48/10, 8, 1/10]}]]]] === {-1};
DeguaCheck["gbh.c6_zero_shell", "sec:dust (GBH example)", "diagnostic", Abs[zero - 4.741241858] < 10^-8 && signs, zero];

(* physical decomposition of DeltaK on the rows of the sampled range *)
rho4pi[x_] := D[MF[y], y]/y^2 /. y -> x; rhobar4pi[x_] := 3 MF[x]/x^3;
HTG[x_] := HF[x]; HLG[x_] := D[y HF[y], y] /. y -> x;
SgG[x_] := (HLG[x] - HTG[x])/3;
parts[x_] := N[{rhobar4pi[x] - rho4pi[x], 3 HTG[x] SgG[x]} /. par, 20];
dK[x_] := N[(-2 EF[x]/x^2 + D[EF[y], y]/y /. y -> x) /. par, 20];
rows = Join[{1/20}, Range[1/4, 6, 1/4]];
shares = Table[Module[{pp = parts[x], d = dK[x]}, {pp[[1]]/d, (pp[[2]] - 0)/d, d}], {x, rows}];
(* the third physical term -3 Sigma^2 is the remainder: dK = density + theta Sigma - 3 Sigma^2 = density + 3 H_T Sigma *)
dens = shares[[All, 1]]; kin = shares[[All, 2]];
DeguaCheck["gbh.deltaK_negative_rows", "sec:dust (GBH example)", "diagnostic", Max[shares[[All, 3]]] < 0, Max[shares[[All, 3]]]];
DeguaCheck["gbh.share_ranges", "sec:dust (GBH example)", "diagnostic",
  Round[100 Min[dens]] == 60 && Round[100 Max[dens]] == 73 && Round[100 Min[kin]] == 27 && Round[100 Max[kin]] == 40,
  {Min[dens], Max[dens], Min[kin], Max[kin]}];

(* relative defect at R = 1 Gpc, L = 0.1 Gpc, effective D^2 = 3 L^4/4 - C6 L^6 *)
L = 1/10; v = N[{c6, c7, c8} /. r -> 1, 20];
terms = N[(4/3) {v[[1]] L^2, v[[2]] L^3, (v[[3]] + 4 v[[1]]^2/3) L^4}, 10];
DeguaCheck["gbh.relative_defect_terms", "sec:dust (GBH example)", "diagnostic",
  Round[terms[[1]] 10^7] == 406 && Round[terms[[2]] 10^9] == -629 && Round[terms[[3]] 10^10] == -166, terms];
(* shipped table, read by python/independent_gbh_and_centre.py (rows of the sampled range, Gpc units) *)
cols = {"r_Gpc", "Omega_M", "H_T_100kms_Mpc", "H_L_100kms_Mpc", "Scal", "DeltaK", "density_part_4pi(rho_q-rho)",
   "theta_Sigma", "minus_3_Sigma2", "C6", "C7", "C8_equal_edges"};
row[x_] := N[Join[{x, OmF[x] /. par, (HF[x] /. par)/hconv, (HLG[x] /. par)/hconv,
     -4 D[y EF[y], y]/y^2 /. y -> x /. par, dK[x], parts[x][[1]],
     (HLG[x] + 2 HTG[x]) SgG[x] /. par, -3 SgG[x]^2 /. par}, {c6, c7, c8} /. r -> x], 20];
DeguaWriteData["gbh_table.json", <|"columns" -> cols, "rows" -> Map[N, row /@ rows, {2}]|>];
DeguaFinish["example_gbh"];

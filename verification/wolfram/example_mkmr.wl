(* Example of Section sec:dust: the swiss-cheese hole of Marra, Kolb, Matarrese and Riotto, PRD 76 (2007) 123004, eqs. (8)-(10).
   Units of their Tab. I: lengths and times in (6 Pi rho_C0)^(-1/2) = 2857 Mpc, densities in rho_C0, so rho (G = c = 1) = rho_MKM/(6 Pi).
   Initial slice tbar = -0.8 with Y(r, tbar) = r and uniform H = 10/3;
   rho_MKM = A exp[-(r - rM)^2/(2 s^2)] + eps inside r_h, 25 outside; eps = 0.0025, r_h = 0.042, s = r_h/10, rM = 0.037,
   printed amplitude A = 50.59. E = H^2 r^2/2 - M/r. Evolution: Rdd = -M/R^2 with its r-derivatives, to t = -0.4 and t = 0.
   Values printed in the paper and checked here:
   - initial slice: C6 = (25 - rho_MKM)/18 for equal edges (exact), inner zero r = 0.032013, script A = 0 exactly at rM;
   - evolved slices t = -0.4, 0: inner zero of C6 at 0.031780, 0.031596; zero of script A at 0.036754, 0.036610
     (bracketed on the grid, then located by Brent's method on the single-shell evolution);
   - maximum shear share 46% and 57%; cumulative Gauss law discrepancy about 4e-9;
   - E(r_h) = -2e-6, exact compensating amplitude 50.5797, density jump 0.36% (0.38% after exact compensation) with an
     outer zero of C6 inside the last 0.1% of the hole, e1 = -2.5e-13, local scale 1.4 Mpc.
   Printed values are compared after rounding to the printed precision.
   Legacy name in the working tree: LTB/MKM/MKM_swiss_cheese_wolfram.wl (figure and CSV outputs are not reproduced). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

wp = 40; num[x_] := SetPrecision[x, wp];
eps = num[25/10000]; rh = num[42/1000]; s = rh/10; rM = num[37/1000]; amp = 5059/100; A0 = num[amp]; Hb = num[10/3]; tb = num[-8/10];
rhoM[r_] := A0 Exp[-(r - rM)^2/(2 s^2)] + eps;
rho[r_] := rhoM[r]/(6 Pi);
Mgen = Integrate[4 Pi (aa Exp[-(x - mm)^2/(2 ss^2)] + ee)/(6 Pi) x^2, {x, 0, rr}, Assumptions -> rr > 0 && ss > 0 && mm > 0];
Mf[r_] = Mgen /. {aa -> A0, mm -> rM, ss -> s, ee -> eps, rr -> r};
Ef[r_] = Hb^2 r^2/2 - Mf[r]/r;

(* matching data of the published profile *)
Aexact = A /. Solve[(3/rh^3) (6 Pi/(4 Pi)) (Mgen /. {mm -> rM, ss -> s, ee -> eps, rr -> rh, aa -> A}) == 25, A][[1]];
ErH = N[Ef[rh], 20]; jump = N[(rhoM[rh] - 25)/25, 10];
DeguaCheck["mkmr.matching_defects", "sec:dust (MKMR example)", "diagnostic",
  Round[10^4 Aexact] == 505797 && Round[ErH/10^-6] == -2 && Round[10^4 jump] == -36, {Aexact, ErH, jump}];
(* the jump persists after exact compensation (0.38%), and on the initial slice C6 = (25 - rho)/18 has an outer zero
   where the Gaussian falls back to rho = 25, inside the last 0.1% of the hole, for both amplitudes *)
rhoMexact[r_] := Aexact Exp[-(r - rM)^2/(2 s^2)] + eps;
jumpExact = N[(rhoMexact[rh] - 25)/25, 10];
outer = {x /. FindRoot[rhoM[x] - 25, {x, rM + s, rh}, Method -> "Brent", WorkingPrecision -> 30],
   x /. FindRoot[rhoMexact[x] - 25, {x, rM + s, rh}, Method -> "Brent", WorkingPrecision -> 30]};
DeguaCheck["mkmr.outer_zero_and_persistent_jump", "sec:dust (MKMR example)", "diagnostic",
  Round[10^4 jumpExact] == -38 && And @@ Thread[rh - outer > 0] && And @@ Thread[rh - outer < 10^-3 rh] &&
   (25 - rhoM[rh]) > 0 && (25 - rhoMexact[rh]) > 0, {jumpExact, outer}];

(* initial slice, R = r, Sigma = 0 *)
eF[r_] = Ef[r]/r^2; DK0[r_] = r D[eF[r], r]; S30[r_] = -4 D[r Ef[r], r]/r^2;
c60[r_] = -S30[r]/48; A70[r_] = r^-2 D[r^3 DK0[r], r];
xs = Symbol["xs"];
(* exact: M' = (2/3) r^2 rho_MKM for the Gaussian profile, and C6 = -Scal/48 = (25 - rho_MKM)/18 for any profile when H = 10/3 *)
c6Generic = 1/48 (-4 D[xs (100/9 xs^2/2 - mm[xs]/xs), xs]/xs^2) /. Derivative[1][mm][xs] -> (2/3) xs^2 prof[xs];
DeguaCheck["mkmr.initial_c6_density", "sec:dust (MKMR example)", "exact",
  Simplify[D[Mgen, rr] - (2/3) rr^2 (aa Exp[-(rr - mm)^2/(2 ss^2)] + ee)] === 0 &&
   Simplify[-c6Generic - (25 - prof[xs])/18] === 0,
  "M' = 4 Pi r^2 rho; Scal = 16 Pi rho - 6 H^2 with H = 10/3"];
z60 = x /. FindRoot[c60[x], {x, num[30/1000], num[35/1000]}, Method -> "Brent", WorkingPrecision -> 30];
DeguaCheck["mkmr.initial_c6_zero", "sec:dust (MKMR example)", "diagnostic", Round[z60 10^6] == 32013, z60];
(* exact: script A = 12 r d_r C6 for any profile (initial slice, R = r), C6 = (25 - rho)/18, and rho' = 0 at the Gaussian peak *)
eGeneric = (100/9 xs^2/2 - mm[xs]/xs)/xs^2;
AGeneric = xs^-2 D[xs^3 xs D[eGeneric, xs], xs];
DeguaCheck["mkmr.initial_A_zero_at_peak", "sec:dust (MKMR example)", "exact",
  Simplify[(AGeneric - 12 xs D[-c6Generic, xs]) /. {Derivative[1][mm][xs] -> (2/3) xs^2 prof[xs],
       Derivative[2][mm][xs] -> D[(2/3) xs^2 prof[xs], xs]}] === 0 &&
   (D[aa Exp[-(rr - mm)^2/(2 ss^2)] + ee, rr] /. rr -> mm) === 0 &&
   Sign[N[A70[rM - s/10]]] != Sign[N[A70[rM + s/10]]],
  {N[A70[rM - s/10]], N[A70[rM + s/10]]}];
(* e1 = d_r(E/r^2) at r = 0, from the exact series (pointwise evaluation near 0 loses all digits to cancellation) *)
e1 = N[SeriesCoefficient[Series[(100/9)/2 - (Mgen /. {aa -> amp, mm -> 37/1000, ss -> 42/10000, ee -> 25/10000})/rr^3,
      {rr, 0, 1}], 1], 20];
DeguaCheck["mkmr.initial_e1", "sec:dust (MKMR example)", "diagnostic", Round[10 e1/10^-13] == -25, e1];

(* evolution of R, R', R'' along each shell *)
M1[r_] = D[Mf[r], r]; M2[r_] = D[Mf[r], {r, 2}]; Ef1[r_] = D[Ef[r], r]; Ef2[r_] = D[Ef[r], {r, 2}];
times = {num[-4/10], num[0]};
evolve[r00_?NumericQ] := evolve[r00] = Module[{sol, r0 = SetPrecision[r00, wp], m, m1, m2},
  m = Mf[r0]; m1 = M1[r0]; m2 = M2[r0];
  sol = NDSolve[{R0''[t] == -m/R0[t]^2,
     R1''[t] == -m1/R0[t]^2 + 2 m R1[t]/R0[t]^3,
     R2''[t] == -m2/R0[t]^2 + 4 m1 R1[t]/R0[t]^3 + 2 m R2[t]/R0[t]^3 - 6 m R1[t]^2/R0[t]^4,
     R0[tb] == r0, R0'[tb] == Hb r0, R1[tb] == 1, R1'[tb] == Hb, R2[tb] == 0, R2'[tb] == 0},
    {R0, R1, R2}, {t, tb, 0}, WorkingPrecision -> 30, PrecisionGoal -> 18, AccuracyGoal -> 30, MaxSteps -> 10^6][[1]];
  Table[{r0, R0[tt], R1[tt], R2[tt], R0'[tt], R1'[tt]} /. sol, {tt, times}]];
(* slice quantities at one shell: {C6, DeltaK, density part, 3 H_T Sigma, script A, R, R', E, Kerr check, Hamiltonian check} *)
shell[r0_?NumericQ, k_] := Module[{d = evolve[r0][[k]], R, R1, R2, Rd, Rd1, E0, E1, E2, dk, dkR, S3, HT, HL, Sg, rh4, rq4},
  {R, R1, R2, Rd, Rd1} = d[[2 ;; 6]]; E0 = Ef[r0]; E1 = Ef1[r0]; E2 = Ef2[r0];
  dk = -2 E0/R^2 + E1/(R R1);
  dkR = (4 E0 R1/R^3 - 2 E1/R^2 + E2/(R R1) - E1 (R1^2 + R R2)/(R R1)^2)/R1;
  S3 = -4 (E0 R1 + R E1)/(R^2 R1);
  HT = Rd/R; HL = Rd1/R1; Sg = (HL - HT)/3; rh4 = M1[r0]/(R^2 R1); rq4 = 3 Mf[r0]/R^3;
  {-S3/48, dk, rq4 - rh4, 3 HT Sg, 3 dk + R dkR, R, R1, E0,
   dk - ((rq4 - rh4) + 3 HT Sg), S3 - (4 rh4 - 2 HT (HT + 2 HL)), -(4 rh4 - 2 HT (HT + 2 HL))/48 R^2 R1}];
rs = Range[rh/400, rh, rh/400];
tab = Table[shell[x, k], {k, 2}, {x, rs}];
DeguaCheck["mkmr.evolved_identities", "prop:dust (MKMR example)", "diagnostic",
  Max[Abs[Flatten[tab[[All, All, 9 ;; 10]]]]] < 10^-10 && Min[tab[[All, All, 7]]] > 0, Max[Abs[Flatten[tab[[All, All, 9 ;; 10]]]]]];

firstChange[k_, col_] := Module[{v = tab[[k, All, col]], i},
  i = First[Flatten[Position[Differences[Sign[v]], _?(# != 0 &)]]]; {rs[[i]], rs[[i + 1]]}];
root[k_, col_] := Module[{br = firstChange[k, col]},
  x /. FindRoot[shellPart[x, k, col], {x, br[[1]], br[[2]]}, Method -> "Brent", WorkingPrecision -> 25, AccuracyGoal -> 12]];
shellPart[x_?NumericQ, k_, col_] := shell[x, k][[col]];
z6 = {root[1, 1], root[2, 1]}; zA = {root[1, 5], root[2, 5]};
DeguaCheck["mkmr.evolved_c6_zeros", "sec:dust (MKMR example)", "diagnostic", Round[z6 10^6] == {31780, 31596}, z6];
DeguaCheck["mkmr.evolved_A_zeros", "sec:dust (MKMR example)", "diagnostic", Round[zA 10^6] == {36754, 36610}, zA];

share = Table[Max[Abs[tab[[k, All, 4]]]/(Abs[tab[[k, All, 3]]] + Abs[tab[[k, All, 4]]])], {k, 2}];
DeguaCheck["mkmr.shear_share", "sec:dust (MKMR example)", "diagnostic", Round[100 share] == {46, 57}, share];

(* cumulative Gauss law: int_0^r C6 dV_q from the kinematic data against R E/12; trapezia on h and 2h with Richardson *)
cum[f_, x_] := FoldList[Plus, f[[1]] x[[1]]/3, MapThread[(#1 + #2)/2 #3 &, {Most[f], Rest[f], Differences[x]}]];
gauss = Table[Module[{fH = tab[[k, All, 11]], ch, c2h, rich, geo},
    ch = cum[fH, rs]; c2h = cum[fH[[1 ;; -1 ;; 2]], rs[[1 ;; -1 ;; 2]]];
    rich = ch[[1 ;; -1 ;; 2]] + (ch[[1 ;; -1 ;; 2]] - c2h)/3;
    geo = (tab[[k, All, 6]] tab[[k, All, 8]]/12)[[1 ;; -1 ;; 2]];
    Max[Abs[rich - geo]]/Max[Abs[geo]]], {k, 2}];
DeguaCheck["mkmr.gauss_cumulative", "prop:dust (MKMR example)", "diagnostic", Max[gauss] < 10^-8 && Round[Max[gauss] 10^9] == 4, gauss];

(* local length scale today at the minimum of R': (R'/sqrt(1+2E)) s, in Mpc *)
iMin = First[Ordering[tab[[2, All, 7]], 1]];
scale = 2857 tab[[2, iMin, 7]]/Sqrt[1 + 2 tab[[2, iMin, 8]]] s;
DeguaCheck["mkmr.local_scale_today", "sec:dust (MKMR example)", "diagnostic", Round[10 scale] == 14, {rs[[iMin]], scale}];
(* shipped tables, read by python/independent_mkmr.py: initial slice on r = k r_h/200, evolved slices on every other point of rs *)
c70[r_] := Sqrt[1 + 2 Ef[r]]/(60 r) (A70[r] + 4 DK0[r]);
initialRows = Table[N[{x, rhoM[x], c60[x], c70[x], DK0[x], A70[x]}, 20], {x, Range[rh/200, rh - rh/200, rh/200]}];
evolvedRows[k_] := Table[Module[{v = tab[[k, i]]},
    N[{rs[[i]], v[[6]]/rs[[i]], (3/2) (M1[rs[[i]]]/(v[[6]]^2 v[[7]])), v[[1]],
      Sqrt[1 + 2 v[[8]]]/(60 v[[6]]) (v[[5]] + 4 v[[2]]), v[[2]], v[[3]], v[[4]], v[[5]]}, 20]], {i, 2, Length[rs], 2}];
DeguaWriteData["mkmr_slices.json", <|
  "initial_columns" -> {"r", "rho_MKM", "C6", "C7_equal_edges", "DeltaK", "A"},
  "evolved_columns" -> {"r", "R/r", "rho_MKM", "C6", "C7_equal_edges", "DeltaK", "density_part", "3_H_T_Sigma", "A"},
  "initial" -> Map[N, initialRows, {2}], "t=-0.4" -> Map[N, evolvedRows[1], {2}], "t=0" -> Map[N, evolvedRows[2], {2}]|>];
DeguaFinish["example_mkmr"];

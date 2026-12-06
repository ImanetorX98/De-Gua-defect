(* Spherically symmetric slices (Section sec:spherical): geometric identities and the sign criterion for C7.
   General gauge R(t, r), E(r); e = E/R^2; d_R = (1/R') d_r; q-average <f>_q = (3/R^3) int f R^2 dR.
   Exact identities:
   - lem:warped:      DeltaK = Kperp - Krad = R d_R e;    Scal = -4 d_r(R E)/(R^2 R');
   - prop:gauss:      <Scal>_q = 6 Kperp, hence DeltaK = (<Scal>_q - Scal)/4;  d_r[int C6 R^2 dR] = d_r[P R E/12];
   - prop:radial:     C7 = al be^2 ga^2 sqrt(1+2E)/(60 R) [al^2 A + 2(be^2+ga^2) DeltaK],  A = R^-2 d_R(R^3 DeltaK);
                      A = 12 R d_R c with c = C6/P = -Scal/48.
   Examples (Section sec:dust): Gaussian void of Clifton-Ferreira-Land on its initial slice, k = k0 exp(-4 ln2 R^2):
   Scal = 0 at R = sqrt(3/(8 ln 2)) and A = 0 at R = sqrt(5/(8 ln 2)) (in units of the FWHM r0), independent of k0;
   tanh void of Garcia-Bellido-Haugbolle (free model, today's slice R = r): A = 0 at R_* = 6.166 Gpc,
   DeltaK < 0 on the sampled range, R E -> 0 at large R (forced zero shell, cor:voids (a)).
   Legacy names in the working tree: LTB/segni/segni_guscio_wolfram.wl, identita_A_C6_wolfram.wl,
   CFL_gaussiana_soglie_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

(* ---- identities in a general gauge ---- *)
Rf = R[t, r]; Ef = EE[r];
Kperp = -2 Ef/Rf^2; Krad = -D[Ef, r]/(Rf D[Rf, r]); DK = Kperp - Krad; S3 = 2 Kperp + 4 Krad;
dR[f_] := D[f, r]/D[Rf, r];
DeguaCheck["sph.deltaK_equals_R_dR_e", "lem:warped", "exact", Simplify[DK - Rf dR[Ef/Rf^2]] === 0, ""];
DeguaCheck["sph.scal_total_derivative", "lem:warped", "exact", Simplify[S3 - (-4 D[Rf Ef, r]/(Rf^2 D[Rf, r]))] === 0, ""];
DeguaCheck["sph.deltaK_from_q_average", "prop:gauss", "exact", Simplify[DK - ((6 Kperp) - S3)/4] === 0, ""];
DeguaCheck["sph.A_equals_12R_dR_c", "prop:radial", "exact", Simplify[Rf^-2 dR[Rf^3 DK] - 12 Rf dR[-S3/48]] === 0, ""];

(* ---- C7 radial form and Gauss law against the Christoffel extraction ---- *)
Block[{R, t},
  Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "ltb_coefficients_kernel.wl"}]];
  dk = (-2 EE[r]/RR[r]^2) + D[EE[r], r]/(RR[r] D[RR[r], r]);
  dRR[f_] := D[f, r]/D[RR[r], r];
  c7radial = al be^2 ga^2 Sqrt[1 + 2 EE[r]]/(60 RR[r]) (al^2 RR[r]^-2 dRR[RR[r]^3 dk] + 2 (be^2 + ga^2) dk);
  i5 = Simplify[C7 - c7radial, RR'[r] > 0 && RR[r] > 0 && 1 + 2 EE[r] > 0];
  i6 = Simplify[C6 RR[r]^2 D[RR[r], r] - D[al^2 be^2 ga^2 RR[r] EE[r]/12, r]];
];
DeguaCheck["sph.c7_radial_form", "prop:radial", "exact", i5 === 0, i5];
DeguaCheck["sph.gauss_law_c6", "prop:gauss", "exact", i6 === 0, i6];
DeguaCheck["sph.wrong_radial_weight_rejected", "negative control", "exact",
  Block[{R, t}, Simplify[C7 - c7radial (1 + 1/100), RR'[r] > 0 && RR[r] > 0 && 1 + 2 EE[r] > 0] =!= 0], ""];

(* ---- Gaussian void (CFL, profile (a)), initial slice R = r, 2E = -k r^2 ---- *)
u = 4 Log[2]; eCFL[x_] := -k0/2 Exp[-u x^2];
scalCFL = Simplify[-4 (3 eCFL[x] + x eCFL'[x])];
aCFL = Simplify[D[x^3 x eCFL'[x], x]/x^2];
zeroScal = x /. Solve[scalCFL == 0 && x > 0, x];
zeroA = x /. Solve[aCFL == 0 && x > 0, x];
DeguaCheck["cfl.scal_zero_radius", "sec:dust (CFL example)", "exact", Simplify[zeroScal - {Sqrt[3/(8 Log[2])]}] === {0}, N[zeroScal, 10]];
DeguaCheck["cfl.A_zero_radius", "sec:dust (CFL example)", "exact", Simplify[zeroA - {Sqrt[5/(8 Log[2])]}] === {0}, N[zeroA, 10]];
DeguaCheck["cfl.printed_values", "sec:dust (CFL example)", "exact",
  Round[10^4 N[Sqrt[3/(8 Log[2])]]] == 7355 && Round[10^4 N[Sqrt[5/(8 Log[2])]]] == 9496, N[{Sqrt[3/(8 Log[2])], Sqrt[5/(8 Log[2])]}, 10]];

(* ---- tanh void (GBH free model), today's slice R = r, units Gpc ---- *)
hconv = 100*1000/299792458*1000;   (* 100 km/s/Mpc in Gpc^-1, exact rational *)
par = {Hin -> 58/100 hconv, Hout -> 49/100 hconv, OmIn -> 13/100, OmOut -> 1, r0 -> 23/10, dr -> 62/100*23/10};
T[x_] := (1 - Tanh[(x - r0)/(2 dr)])/(1 + Tanh[r0/(2 dr)]);
OmF[x_] := OmOut + (OmIn - OmOut) T[x]; HF[x_] := Hout + (Hin - Hout) T[x];
eG[x_] := Evaluate[HF[x]^2 (1 - OmF[x])/2 /. par];
aG[x_] := Evaluate[D[x^4 D[eG[x], x], x]/x^2];
rStar = x /. FindRoot[aG[x], {x, 6, 63/10}, Method -> "Brent", WorkingPrecision -> 30];
DeguaCheck["gbh.A_zero_R_star", "sec:dust (GBH example)", "diagnostic",
  Abs[rStar - 6.1656478803] < 10^-8 && Abs[aG[rStar]] < 10^-20 && aG[6] < 0 && aG[65/10] > 0, rStar];
dkMax = Max[Table[x D[eG[y], y] /. y -> x, {x, Range[1/100, 8, 1/100]}] // N];
DeguaCheck["gbh.deltaK_negative_sampled", "sec:dust (GBH example)", "diagnostic", dkMax < 0, dkMax];
rE40 = N[x^3 eG[x] /. x -> 40, 20];
DeguaCheck["gbh.RE_decays", "cor:voids (a)", "diagnostic", 0 < rE40 < 10^-8, rE40];

DeguaFinish["spherical_slices"];

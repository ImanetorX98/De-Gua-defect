(* Dust slices (Proposition prop:dust): Lemaitre-Tolman-Bondi, Lambda = 0, expanding branch Rdot = sqrt(2E + 2M/R),
   general gauge R(t, r). H_T = Rdot/R, H_L = Rdot'/R', Sigma = (H_L - H_T)/3, 4 pi rho = M'/(R^2 R'),
   4 pi <rho>_q = 3 M / R^3 (no central mass).
   Exact identities:
   - (a) DeltaK = 4 pi (<rho>_q - rho) + 3 H_T Sigma, and 3 H_T Sigma = (R/2) d_R(H_T^2);
   - (b) Scal = 16 pi rho - 2 H_T (H_T + 2 H_L);
   - electric Weyl part of the comoving observers, E_ab = C_acbd u^c u^d with u = d_t (4D Weyl tensor computed from
     the LTB metric): E_11 = -(8 pi/3)(<rho>_q - rho), hence DeltaK = -(3/2) E_11 + 3 H_T Sigma;
   - (e) on a slice with R = r, e = H_T^2/2 - m (m = M/r^3) and 4 pi rho = 3 m + r m' give e_1 = h0 h1 - pi rho_1.
   Negative control: the electric Weyl identity with the wrong sign of <rho>_q - rho is rejected.
   Legacy names in the working tree: LTB/segni/segni_guscio_wolfram.wl, LTB/segni/weyl_elettrico_wolfram.wl,
   LTB/centro/identita_e1_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

Rf = R[t, r]; Mf = M[r]; Ef = EE[r];
Rdot = Sqrt[2 Ef + 2 Mf/Rf];
HT = Rdot/Rf; HL = D[Rdot, r]/D[Rf, r]; Sg = (HL - HT)/3;
rho4 = D[Mf, r]/(Rf^2 D[Rf, r]); rhoq4 = 3 Mf/Rf^3;
Kperp = -2 Ef/Rf^2; Krad = -D[Ef, r]/(Rf D[Rf, r]); DK = Kperp - Krad; S3 = 2 Kperp + 4 Krad;
dR[f_] := D[f, r]/D[Rf, r];
DeguaCheck["dust.anisotropy_density_and_shear", "prop:dust (a)", "exact", Simplify[DK - (rhoq4 - rho4 + 3 HT Sg)] === 0, ""];
DeguaCheck["dust.shear_term_total_derivative", "prop:dust (a)", "exact", Simplify[3 HT Sg - Rf dR[HT^2]/2] === 0, ""];
DeguaCheck["dust.hamiltonian_scal", "prop:dust (b)", "exact", Simplify[S3 - (4 rho4 - 2 HT (HT + 2 HL))] === 0, ""];

(* electric Weyl part from the 4D metric *)
co = {t, r, th, ph};
g = DiagonalMatrix[{-1, D[R[t, r], r]^2/(1 + 2 EE[r]), R[t, r]^2, R[t, r]^2 Sin[th]^2}]; gi = Inverse[g]; n = 4;
Gm = Table[Sum[gi[[i, l]] (D[g[[l, j]], co[[k]]] + D[g[[l, k]], co[[j]]] - D[g[[j, k]], co[[l]]])/2, {l, n}], {i, n}, {j, n}, {k, n}];
Rud = Table[D[Gm[[i, j, l]], co[[k]]] - D[Gm[[i, j, k]], co[[l]]] + Sum[Gm[[i, k, e]] Gm[[e, j, l]] - Gm[[i, l, e]] Gm[[e, j, k]], {e, n}], {i, n}, {j, n}, {k, n}, {l, n}];
Rdd = Table[Sum[g[[i, m]] Rud[[m, j, k, l]], {m, n}], {i, n}, {j, n}, {k, n}, {l, n}];
Ric4 = Table[Sum[Rud[[k, i, k, j]], {k, n}], {i, n}, {j, n}]; Sc4 = Sum[gi[[i, j]] Ric4[[i, j]], {i, n}, {j, n}];
Weyl[a_, b_, c_, d_] := Rdd[[a, b, c, d]] - (g[[a, c]] Ric4[[b, d]] - g[[a, d]] Ric4[[b, c]] - g[[b, c]] Ric4[[a, d]] + g[[b, d]] Ric4[[a, c]])/2 + Sc4 (g[[a, c]] g[[b, d]] - g[[a, d]] g[[b, c]])/6;
E11 = Weyl[2, 1, 2, 1]/g[[2, 2]];
rd = Sqrt[2 EE[r] + 2 MM[r]/R[t, r]];
rules = {Derivative[2, 0][R][t, r] -> D[rd, t] /. Derivative[1, 0][R][t, r] -> rd,
   Derivative[1, 1][R][t, r] -> D[rd, r], Derivative[2, 1][R][t, r] -> D[D[rd, r], t] /. Derivative[1, 0][R][t, r] -> rd,
   Derivative[1, 0][R][t, r] -> rd};
E11s = Simplify[(E11 //. rules) //. rules];
rho4M = D[MM[r], r]/(R[t, r]^2 D[R[t, r], r]); rhoq4M = 3 MM[r]/R[t, r]^3;
DeguaCheck["dust.electric_weyl_radial", "paragraph after prop:dust", "exact", Simplify[E11s + (2/3) (rhoq4M - rho4M)] === 0, E11s];
DeguaCheck["dust.electric_weyl_wrong_sign_rejected", "negative control", "exact", Simplify[E11s - (2/3) (rhoq4M - rho4M)] =!= 0, ""];

(* e_1 on a slice with R = r, generic polynomial profiles of H_T and m = M/r^3 *)
Hx[x_] := h0 + h1 x + h2 x^2; mx[x_] := m0 + m1 x + m2 x^2;
eX = Hx[x]^2/2 - mx[x]; rho4piX = 3 mx[x] + x mx'[x];
e1Id = Simplify[(D[eX, x] /. x -> 0) - (h0 h1 - Pi (D[rho4piX/(4 Pi), x] /. x -> 0))];
DeguaCheck["dust.e1_slopes", "prop:dust (e)", "exact", e1Id === 0, e1Id];
(* the same identity in the parametrisation of Garcia-Bellido-Haugbolle: M = H^2 Om r^3/2, E = H^2 (1-Om) r^2/2 *)
Hg[x_] := h0 + h1 x + h2 x^2; Om[x_] := o0 + o1 x + o2 x^2;
eg = Hg[x]^2 (1 - Om[x])/2; rho4pi = Simplify[D[Hg[x]^2 Om[x] x^3/2, x]/x^2];
DeguaCheck["dust.e1_slopes_gbh_parametrisation", "prop:dust (e)", "exact",
  Simplify[(D[eg, x] /. x -> 0) - (-(D[rho4pi, x] /. x -> 0)/4 + h0 h1)] === 0, ""];
DeguaFinish["dust_slices"];

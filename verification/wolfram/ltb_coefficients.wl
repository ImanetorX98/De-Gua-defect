(* De Gua coefficients on spherically symmetric slices and LTB (proof section: "for the comoving
   Lemaitre-Tolman-Bondi slice ... we extracted intrinsic curvature jets independently"; Proposition prop:radial).
   Checks on lib/ltb_coefficients_kernel.wl:
   - B is diag(Kperp, Krad, Krad) with Kperp = -2E/R^2, Krad = -E'/(R R') (Lemma lem:warped);
   - contracted Bianchi identity div B = 0 holds for the computed jet;
   - equal-edge C7 equals the compact form -(5 dS Kperp' + 2 dS Krad')/120;
   - static Schwarzschild (R = r, E = -M/r): C6 = 0, C7 = M sqrt(1-2M/r) al be^2 ga^2 (be^2+ga^2)/(10 r^4),
     C8 (equal edges) = M^2/(18 r^6) (spatial-slices remark);
   - FLRW slice (R = a r, E = -k r^2/2): C6 = -k al^2 be^2 ga^2/(8 a^2), C7 = 0, C8 = -5 k^2/(64 a^4);
   - E = 0 (flat slice): all three vanish;
   - Hamiltonian constraint: Scal = 16 pi rho - (2/3) theta^2 + 6 Sigma^2 for dust.
   Writes <data>/ltb_coefficients.json (C6, C7, C8 equal edges) for python/ltb_crosscheck.py.
   Legacy name in the working tree: LTB/LTB_coefficienti_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "ltb_coefficients_kernel.wl"}]];

DeguaCheck["ltb.B_diagonal_Kperp_Krad", "lem:warped", "exact", chkB === ConstantArray[0, {3, 3}], chkB];
divB = Simplify[Table[Sum[Po[[m, m, j]], {m, 3}], {j, 3}]];
DeguaCheck["ltb.bianchi_div_B", "Section 1 (Bianchi)", "exact", divB === {0, 0, 0}, divB];
DeguaCheck["ltb.c7_equal_edges_compact", "prop:radial", "exact", Simplify[(C7 /. {al -> 1, be -> 1, ga -> 1}) - C7eqCompact] === 0, ""];
schw = {RR -> Function[x, x], EE -> Function[x, -MM/x]};
flrw = {RR -> Function[x, aa x], EE -> Function[x, -kk x^2/2]};
flat = {EE -> Function[x, 0]};
vSchw = Simplify[{C6, C7, C8eq} /. schw, MM > 0 && r > 2 MM];
DeguaCheck["ltb.schwarzschild", "spatial-slices remark", "exact",
  Simplify[vSchw - {0, MM Sqrt[1 - 2 MM/r] al be^2 ga^2 (be^2 + ga^2)/(10 r^4), MM^2/(18 r^6)}, MM > 0 && r > 2 MM] === {0, 0, 0}, vSchw];
vFlrw = Simplify[{C6, C7, C8eq} /. flrw, aa > 0];
DeguaCheck["ltb.flrw", "constant-curvature remark", "exact",
  Simplify[vFlrw - {-kk al^2 be^2 ga^2/(8 aa^2), 0, -5 kk^2/(64 aa^4)}, aa > 0] === {0, 0, 0}, vFlrw];
vFlat = Simplify[{C6, C7, C8eq} /. flat];
DeguaCheck["ltb.flat_slice_vanishes", "prop:radial", "exact", vFlat === {0, 0, 0}, vFlat];
hamilton = Module[{Rt = Rf[t, r], Mt = Mf[r], Et = EF[r], a1, b1, rho, S3, Rdot},
   Rdot = Sqrt[2 Et + 2 Mt/Rt]; a1 = D[Rdot, r]/D[Rt, r]; b1 = Rdot/Rt;
   rho = D[Mt, r]/(4 Pi Rt^2 D[Rt, r]); S3 = -4 D[Et Rt, r]/(Rt^2 D[Rt, r]);
   Simplify[S3 + (a1 + 2 b1)^2 - (a1^2 + 2 b1^2) - 16 Pi rho]];
DeguaCheck["ltb.hamiltonian_constraint", "prop:dust (b)", "exact", hamilton === 0, hamilton];
DeguaCheck["ltb.wrong_schwarzschild_c8_rejected", "negative control", "exact",
  Simplify[vSchw[[3]] - MM^2/(16 r^6), MM > 0 && r > 2 MM] =!= 0, ""];
DeguaWriteData["ltb_coefficients.json", <|"C6" -> ToString[C6, InputForm], "C7" -> ToString[C7, InputForm], "C8_equal_edges" -> ToString[C8eq, InputForm]|>];
DeguaFinish["ltb_coefficients"];

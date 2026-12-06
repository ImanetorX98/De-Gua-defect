(* Local comparison with space forms and rigidity (prop:localcomparison, thm:rigidity, and the two remarks
   after the rigidity theorem). At first order Delta - Delta_kappa = L^6 f(X), with X = B - kappa id and
   f = C6 evaluated on X (C6 is linear in B).
   Exact checks:
   - explicit counterexample X = v v^T, v = (1,1,1), equal edges: f = 5/8 > 0 although sec >= kappa;
   - strictly positive perturbation X = v v^T + id/2: f = 9/16 > 0;
   - S^2(1/sqrt 3) x R: B has eigenvalues 3, 0, 0 (product of a round sphere of curvature 3 and a line);
   - principal frames: f = -alpha^2 beta^2 gamma^2 (Scal - 6 kappa)/48;
   - isotropic X = c id with c > 0: f < 0 for every shape.
   Diagnostic: a randomised maximisation of f over rotations and shapes in [0.2, 5]^3 (fixed seed), positive
   for anisotropic X, non-positive for X = id.
   Legacy name in the working tree: confronto/test_congettura_locale.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

f[X_, {p1_, p2_, p3_}] := -p1^2 p2^2 p3^2 Tr[X]/24 + (p1^2 + p2^2 + p3^2) (p1 p2 p3^2 X[[1, 2]] + p1 p2^2 p3 X[[1, 3]] + p1^2 p2 p3 X[[2, 3]])/12;
vvT = ConstantArray[1, {3, 3}];
DeguaCheck["rigidity.counterexample_equal_edges", "prop:localcomparison (b), explicit-example remark", "exact",
  f[vvT, {1, 1, 1}] === 5/8, f[vvT, {1, 1, 1}]];
DeguaCheck["rigidity.strictly_positive_perturbation", "prop:localcomparison (b)", "exact",
  f[vvT + IdentityMatrix[3]/2, {1, 1, 1}] === 9/16, f[vvT + IdentityMatrix[3]/2, {1, 1, 1}]];
(* B of S^2(r) x R with r = 1/sqrt 3: only the plane tangent to S^2 is curved, K = 1/r^2 = 3;
   its normal is the line direction, so in a frame (line, sphere, sphere) B = diag(3, 0, 0). *)
eigProduct = Eigenvalues[DiagonalMatrix[{1/(1/Sqrt[3])^2, 0, 0}]];
DeguaCheck["rigidity.product_example_eigenvalues", "explicit-example remark", "exact",
  Sort[eigProduct] === {0, 0, 3} && Sort[Eigenvalues[vvT]] === {0, 0, 3}, eigProduct];
principal = Simplify[f[DiagonalMatrix[{x1, x2, x3}], {al, be, ga}] - (-(al be ga)^2 (2 (x1 + x2 + x3 + 3 kap) - 6 kap)/48)];
DeguaCheck["rigidity.principal_frames_see_scalar", "rem:principalcomparison", "exact", principal === 0, principal];
isotropic = Simplify[f[cc IdentityMatrix[3], {al, be, ga}]];
DeguaCheck["rigidity.isotropic_negative", "prop:localcomparison (a)", "exact",
  Simplify[isotropic + cc al^2 be^2 ga^2/8] === 0, isotropic];

rot[t1_, t2_, t3_] := RotationMatrix[t1, {0, 0, 1}] . RotationMatrix[t2, {0, 1, 0}] . RotationMatrix[t3, {0, 0, 1}];
fmax[X_] := First@NMaximize[{f[rot[t1, t2, t3] . X . Transpose[rot[t1, t2, t3]], {a, b, c}],
     0.2 <= a <= 5 && 0.2 <= b <= 5 && 0.2 <= c <= 5}, {t1, t2, t3, a, b, c},
    Method -> {"DifferentialEvolution", "RandomSeed" -> 2026}];
scan = {fmax[IdentityMatrix[3]], fmax[DiagonalMatrix[{1, 0, 0}]], fmax[DiagonalMatrix[{3, 2, 1}]]};
DeguaCheck["rigidity.scan_isotropic_nonpositive", "prop:localcomparison (a)", "diagnostic", scan[[1]] <= 10^-9, scan[[1]]];
DeguaCheck["rigidity.scan_anisotropic_positive", "prop:localcomparison (b)", "diagnostic", scan[[2]] > 0 && scan[[3]] > 0, Rest[scan]];

DeguaFinish["comparison_and_rigidity"];

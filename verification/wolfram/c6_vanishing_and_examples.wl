(* C6 in special geometries and the last step of cor:C6 (b).
   - Constant curvature B = k id: C6 = -k alpha^2 beta^2 gamma^2 / 8 for every shape (constant-curvature remark).
   - Static Schwarzschild slice (B proportional to 3 r r^T - id): C6 = 0 in the radial frame for every shape
     (spatial-slices remark), but not in a generic tilted frame (sign-indefinite example).
   - cor:C6 (b), last step: a trace-free B with all eigenvalues equal vanishes.
   Legacy name in the working tree: classificazione_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

c6[mat_, aa_, bb_, cc_] := -(aa bb cc)^2 Tr[mat]/24 + (aa^2 + bb^2 + cc^2) (aa bb cc^2 mat[[1, 2]] + aa bb^2 cc mat[[1, 3]] + aa^2 bb cc mat[[2, 3]])/12;
schw[rv_] := 3 Outer[Times, rv, rv] - IdentityMatrix[3];

constant = Factor[c6[k IdentityMatrix[3], a, b, c]];
DeguaCheck["c6.constant_curvature_any_shape", "constant-curvature remark", "exact",
  Simplify[constant + k a^2 b^2 c^2/8] === 0, constant];
radial = Factor[c6[schw[{1, 0, 0}], a, b, c]];
DeguaCheck["c6.schwarzschild_radial_frame_vanishes", "spatial-slices remark", "exact", radial === 0, radial];
tilted = {c6[schw[{1/Sqrt[2], 1/Sqrt[2], 0}], 1, 1, 1], c6[schw[{1/Sqrt[2], -1/Sqrt[2], 0}], 1, 1, 1]};
DeguaCheck["c6.schwarzschild_tilted_frame_both_signs", "cor:C6 (b)", "exact", tilted === {3/8, -3/8}, tilted];
lastStep = Reduce[l1 + l2 + l3 == 0 && l1 == l2 && l2 == l3, {l1, l2, l3}, Reals];
DeguaCheck["c6.equal_tracefree_eigenvalues_vanish", "cor:C6 (b)", "exact",
  lastStep === (l1 == 0 && l2 == 0 && l3 == 0), lastStep];

DeguaFinish["c6_vanishing_and_examples"];

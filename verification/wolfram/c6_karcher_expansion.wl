(* C6 from the Karcher expansion of the four faces (Theorem thm:main (i)), and its two corollaries
   in a fixed frame (cor:principal, cor:C6 (a)).
   Setting: normal coordinates at p, edges a e1, b e2, c e3 (a, b, c play the role of L alpha, L beta, L gamma).
   B is the curvature operator on bivectors (Hodge convention of the paper), components b11 ... b33.
   Each face is parametrised by barycentric weights (1-s-t, s, t); its first Karcher displacement is
   (1/3) sum_k w_k q(v_k, z) with q(v, z) = -v x (B (v x z)), and the induced metric correction adds
   -(1/3) R(e_i, z, e_j, z). The area correction of a face is det(G) <tr(G^-1 dG)>/4.
   Legacy name in the working tree: verifica_simbolica_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

bmat = {{b11, b12, b13}, {b12, b22, b23}, {b13, b23, b33}};
q[v_, z_] := -Cross[v, bmat . Cross[v, z]];
faceCorrection[vv_] := Module[{weights = {1 - s - t, s, t}, z, edges, gram, disp, dg, tr, avg},
  z = weights . vv; edges = {vv[[2]] - vv[[1]], vv[[3]] - vv[[1]]};
  gram = Table[edges[[i]] . edges[[j]], {i, 2}, {j, 2}];
  disp = Expand[Sum[weights[[k]] q[vv[[k]], z], {k, 3}]/3];
  dg = Table[edges[[i]] . D[disp, {s, t}[[j]]] + edges[[j]] . D[disp, {s, t}[[i]]] -
      Cross[edges[[i]], z] . bmat . Cross[edges[[j]], z]/3, {i, 2}, {j, 2}];
  tr = Together[Tr[Inverse[gram] . dg]];
  avg = 2 Integrate[Expand[tr], {s, 0, 1}, {t, 0, 1 - s}, GenerateConditions -> False];
  Factor[Det[gram] avg/4]];

origin = {0, 0, 0}; v1 = {a, 0, 0}; v2 = {0, b, 0}; v3 = {0, 0, c};
opposite = faceCorrection[{v1, v2, v3}];
incident = faceCorrection /@ {{origin, v2, v3}, {origin, v3, v1}, {origin, v1, v2}};
defect6 = Factor[opposite - Total[incident]];

(* Theorem thm:main (i), written with a, b, c in place of L alpha, L beta, L gamma *)
c6Formula = -(a b c)^2 Tr[bmat]/24 + (a^2 + b^2 + c^2) (a b c^2 b12 + a b^2 c b13 + a^2 b c b23)/12;
DeguaCheck["c6.karcher_equals_formula", "thm:main (i)", "exact",
  FullSimplify[defect6 - c6Formula] === 0, defect6];

(* negative control: a mutated coefficient (1/12 instead of 1/24 in front of tr B) must be rejected *)
mutated = -(a b c)^2 Tr[bmat]/12 + (a^2 + b^2 + c^2) (a b c^2 b12 + a b^2 c b13 + a^2 b c b23)/12;
DeguaCheck["c6.mutated_formula_rejected", "negative control", "exact", FullSimplify[defect6 - mutated] =!= 0, FullSimplify[defect6 - mutated]];

(* cor:principal: in a principal frame C6 = -alpha^2 beta^2 gamma^2 Scal/48, with Scal = 2 tr B *)
principal = Factor[c6Formula /. {b12 -> 0, b13 -> 0, b23 -> 0}];
DeguaCheck["c6.principal_frame", "cor:principal", "exact",
  Simplify[principal - (-(a b c)^2 (2 Tr[bmat])/48)] === 0, principal];

(* cor:C6 (a): C6 = 0 for all ratios in a fixed frame iff B is diagonal and tr B = 0 *)
poly = Expand[24 c6Formula];
allShapes = Quiet[Solve[Thread[Last /@ CoefficientRules[poly, {a, b, c}] == 0], {b11, b22, b33, b12, b13, b23}], Solve::svars];
DeguaCheck["c6.vanishing_fixed_frame", "cor:C6 (a)", "exact",
  allShapes === {{b33 -> -b11 - b22, b12 -> 0, b13 -> 0, b23 -> 0}}, allShapes];

DeguaFinish["c6_karcher_expansion"];

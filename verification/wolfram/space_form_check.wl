(* Space-form check (constant-curvature remark after thm:main), computed without Theorem thm:main.
   Unit 3-sphere in R^4 (K = 1): p = (1,0,0,0), q_i = cos(a_i) p + sin(a_i) e_{i+1}; the edges are geodesics
   orthogonal at p. In a space form the Karcher faces are geodesic triangles on totally geodesic 2-spheres,
   whose areas are exact (Van Oosterom-Strackee): tan(E/2) = sqrt(Gram(u,v,w)) / (1 + u.v + v.w + w.u).
   Checks: coefficients of L^6, L^7, L^8 of the defect against the theorem at B = K id (K = 1; general K by
   homogeneity), and McConnell's identity cos(D/2) = prod cos(A_i/2) + prod sin(A_i/2) on the sphere
   (at one rational point, 100-digit arithmetic), with the hyperbolic sign as a negative control.
   Legacy name in the working tree: curvatura_costante/caso_costante_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

p = {1, 0, 0, 0}; vertex[x_, k_] := Cos[x] p + Sin[x] UnitVector[4, k + 1];
area[u_, v_, w_] := 2 ArcTan[Sqrt[Det[{u, v, w} . Transpose[{u, v, w}]]]/(1 + u . v + v . w + w . u)];
{q1, q2, q3} = {vertex[a, 1], vertex[b, 2], vertex[c, 3]};
A1 = area[p, q2, q3]; A2 = area[p, q3, q1]; A3 = area[p, q1, q2]; D0 = area[q1, q2, q3];

defect = (D0^2 - A1^2 - A2^2 - A3^2) /. {a -> L al, b -> L be, c -> L ga};
ser = Normal@Series[defect, {L, 0, 8}];
pos = al > 0 && be > 0 && ga > 0; H = al^2 + be^2 + ga^2;
c6 = Simplify[Coefficient[ser, L, 6], pos]; c7 = Simplify[Coefficient[ser, L, 7], pos]; c8 = Simplify[Coefficient[ser, L, 8], pos];
DeguaCheck["spaceform.c6", "thm:main (i) at B = K id", "exact", Simplify[c6 + al^2 be^2 ga^2/8] === 0, c6];
DeguaCheck["spaceform.c7_vanishes", "thm:main (ii) at B = K id", "exact", c7 === 0, c7];
DeguaCheck["spaceform.c8", "thm:main (iii), constant-curvature remark", "exact", Simplify[c8 + 5 al^2 be^2 ga^2 H/192] === 0, c8];

point = {a -> N[31/100, 100], b -> N[47/100, 100], c -> N[22/100, 100]};   (* 100-digit inputs avoid exact-zero precision warnings *)
residualPlus = (Cos[D0/2] - (Cos[A1/2] Cos[A2/2] Cos[A3/2] + Sin[A1/2] Sin[A2/2] Sin[A3/2])) /. point;
residualMinus = (Cos[D0/2] - (Cos[A1/2] Cos[A2/2] Cos[A3/2] - Sin[A1/2] Sin[A2/2] Sin[A3/2])) /. point;
DeguaCheck["spaceform.mcconnell_identity_sphere", "constant-curvature remark", "diagnostic",
  Abs[residualPlus] < 10^-50, residualPlus];
DeguaCheck["spaceform.mcconnell_wrong_sign_detected", "negative control", "diagnostic",
  Abs[residualMinus] > 10^-6, residualMinus];

DeguaFinish["space_form_check"];

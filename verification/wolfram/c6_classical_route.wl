(* Classical route to C6 (Remark rem:classicalC6), independent of the Karcher expansion algebra.
   Ingredients:
   (1) squared side lengths of the opposite face: a_i^2 + a_j^2 - B_kk a_i^2 a_j^2 / 3 (Lemma lem:distance);
   (2) area of a small geodesic triangle in a surface of curvature K: A = A_E (1 + K (l1^2+l2^2+l3^2)/24),
       with A_E the Euclidean area for the same side lengths (Hormander, p. 131);
   (3) curvature of each face = ambient sectional curvature of its plane, K_f = n^T B n (justified in the
       remark via the Gauss equation);
   (4) incident faces are right-angled, so A_E = a_i a_j / 2 at first order.
   Also checks the sphere: area and hypotenuse of a right spherical triangle.
   Legacy name in the working tree: C6_a_mano_wolfram.wl / C6_classico_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];

B = {{b11, b12, b13}, {b12, b22, b23}, {b13, b23, b33}};
a1 = al L; a2 = be L; a3 = ga L;
heron16[x_, y_, z_] := 2 (x y + x z + y z) - (x^2 + y^2 + z^2);   (* 16 A_E^2 from squared sides *)
l12 = a1^2 + a2^2 - b33 a1^2 a2^2/3; l13 = a1^2 + a3^2 - b22 a1^2 a3^2/3; l23 = a2^2 + a3^2 - b11 a2^2 a3^2/3;
normal = {a2 a3, a3 a1, a1 a2}; unitNormal = normal/Sqrt[normal . normal]; KD = unitNormal . B . unitNormal;
D2 = heron16[l12, l13, l23]/16 (1 + KD (l12 + l13 + l23)/12);
A1sq = (a2 a3/2)^2 (1 + b11 (2 a2^2 + 2 a3^2)/12);
A2sq = (a3 a1/2)^2 (1 + b22 (2 a3^2 + 2 a1^2)/12);
A3sq = (a1 a2/2)^2 (1 + b33 (2 a1^2 + 2 a2^2)/12);
defect = D2 - A1sq - A2sq - A3sq;
c6Classical = Simplify[SeriesCoefficient[Series[defect, {L, 0, 6}], 6]];
H = al^2 + be^2 + ga^2;
c6Theorem = -al^2 be^2 ga^2 (b11 + b22 + b33)/24 + H/12 (al be ga^2 b12 + al be^2 ga b13 + al^2 be ga b23);
DeguaCheck["c6.classical_route_equals_theorem", "rem:classicalC6", "exact",
  Simplify[c6Classical - c6Theorem] === 0, c6Classical];
(* negative control: omitting the side shortening of the opposite face must give the wrong sign of tr B *)
c6NoSides = Simplify[SeriesCoefficient[Series[(heron16[a1^2 + a2^2, a1^2 + a3^2, a2^2 + a3^2]/16 (1 + KD (2 H L^2)/12)) - A1sq - A2sq - A3sq, {L, 0, 6}], 6]];
DeguaCheck["c6.without_side_shortening_rejected", "negative control", "exact",
  Simplify[c6NoSides - c6Theorem] =!= 0 && Simplify[(c6NoSides - c6Theorem) /. {b12 -> 0, b13 -> 0, b23 -> 0}] =!= 0, c6NoSides - c6Theorem];
sideTerm = Simplify[SeriesCoefficient[Series[heron16[l12, l13, l23]/16, {L, 0, 6}], 6]];
DeguaCheck["c6.side_shortening_term", "rem:classicalC6", "exact",
  Simplify[sideTerm + al^2 be^2 ga^2 (b11 + b22 + b33)/12] === 0, sideTerm];

(* sphere K = 1: right triangle with legs x, y *)
sphArea = ArcTan[Tan[a]/Sin[b]] + ArcTan[Tan[b]/Sin[a]] - Pi/2;
areaSeries = Normal@Series[sphArea /. {a -> t x, b -> t y}, {t, 0, 4}];
DeguaCheck["sphere.right_triangle_area", "rem:classicalC6", "exact",
  Simplify[Coefficient[areaSeries, t, 4] - x y (x^2 + y^2)/24] === 0 &&
   Simplify[Coefficient[areaSeries, t, 2] - x y/2] === 0, areaSeries];
hypSeries = Normal@Series[ArcCos[Cos[t x] Cos[t y]]^2, {t, 0, 4}];
DeguaCheck["sphere.hypotenuse_shortening", "lem:distance", "exact",
  Simplify[hypSeries - (t^2 (x^2 + y^2) - t^4 x^2 y^2/3)] === 0, hypSeries];

DeguaFinish["c6_classical_route"];

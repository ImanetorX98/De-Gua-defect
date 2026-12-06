(* Cross-check of two independent implementations of Theorem thm:main (ii), (iii), for arbitrary edge ratios.
   Pipeline A (Claude Code): the C7 kernel lib/c7_karcher_kernel.wl, the C8 linear kernel lib/c8_linear_karcher_kernel.wl
   and the C8 face pipeline lib/c8_karcher_faces.wl (with a generic symmetric B and zero second jet).
   Pipeline B (Codex): the tables <data>/general_coefficients.wl built by build_coefficient_tables.py from the producers.
   C7 is compared modulo the contracted Bianchi identity; the C8 linear sector modulo the double contraction
   sum K[n,m,m,n] (exact by Section 1); the C8 quadratic sector exactly.
   Legacy name in the working tree: audit_cc_2026_10_27/confronto_formule_codex.wl (equal edges only there). *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];
libDir = FileNameJoin[{DirectoryName[$InputFileName], "..", "lib"}];
Get[DeguaDataFile["general_coefficients.wl"]];   (* dgC6, dgC7, dgC8quadratic, dgC8linear *)

(* C7 *)
Get[FileNameJoin[{libDir, "c7_karcher_kernel.wl"}]];
bia7 = {P[1, 1, 1] -> -P[2, 1, 2] - P[3, 1, 3], P[1, 1, 2] -> -P[2, 2, 2] - P[3, 2, 3], P[1, 1, 3] -> -P[2, 2, 3] - P[3, 3, 3]};
r7 = Expand[(d7K - dgC7) /. bia7];
DeguaCheck["pipelines.c7_agree", "thm:main (ii)", "exact", r7 === 0, r7];

(* C8 linear sector *)
Get[FileNameJoin[{libDir, "c8_linear_karcher_kernel.wl"}]];
sy2[i_, j_] := Sort[{i, j}]; Kc2[m_, n_, i_, j_] := K[Sequence @@ sy2[m, n], Sequence @@ sy2[i, j]];
dbl = Sum[Kc2[n, m, m, n], {n, 3}, {m, 3}];
res8 = Together[d8lin - dgC8linear];
kv = Union[Cases[{d8lin, dgC8linear, dbl}, _K, Infinity]];
sol = Solve[Thread[CoefficientArrays[Expand[Numerator[Together[res8 - mu0 dbl]]], kv][[2]] == 0], mu0];
DeguaCheck["pipelines.c8_linear_agree_mod_double_contraction", "thm:main (iii)", "exact", sol =!= {}, {res8 === 0, sol}];

(* C8 quadratic sector, generic symmetric B, arbitrary edges *)
xx = {x1, x2, x3}; ee = IdentityMatrix[3];
bb = {{b11, b12, b13}, {b12, b22, b23}, {b13, b23, b33}}; bdd = ConstantArray[0, {3, 3}];
vertices = {{0, 0, 0}, {a, 0, 0}, {0, b, 0}, {0, 0, c}};
Get[FileNameJoin[{libDir, "c8_karcher_faces.wl"}]];
rq = Together[c8KarcherDefect - dgC8quadratic];
DeguaCheck["pipelines.c8_quadratic_agree", "thm:main (iii)", "exact", rq === 0, rq];
DeguaCheck["pipelines.c8_quadratic_perturbation_rejected", "negative control", "exact",
  Together[c8KarcherDefect - dgC8quadratic - a^2 b^2 c^2 b11^2/1000] =!= 0, ""];
DeguaFinish["compare_pipelines"];

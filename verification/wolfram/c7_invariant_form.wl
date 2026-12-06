(* Invariant form of C7 (Theorem thm:main (ii)) and corollary cor:C7 (a), (c), remark after thm:main.
   T[m,i,j] = (nabla_m B)_{ij}, symmetric in (i,j); the contracted Bianchi identity sum_m T[m,m,j] = 0 leaves a
   15-dimensional space V = V3 (7, totally symmetric trace-free part S) + V2 (5, Cotton-York CY) + V1 (3, grad Scal).
   Checks:
   - Casimir spectrum on V is {12 (x7), 6 (x5), 2 (x3)} and the three projections add up to the functional;
   - closed form C7 = a b c [ <W,S> + tr(Y.CY) + w.grad Scal ] with the shape weights W, Y, w of the paper equals
     the Karcher kernel d7K on V; W is trace-free;
   - equal edges: C7 = S(n,n,n)/24 + sum_k S(e_k,e_k,e_k)/20 - (3/400) n.grad Scal, Cotton-York absent (cor:C7 (c));
   - cor:C7 (a): the equal-edge functional is non-zero on V3 and V1, and the shape (1,2,1) is non-zero on V2.
   Negative control: a wrong weight W123 = (2H^2 + |N|^2)/360 must be rejected.
   Legacy names in the working tree: ordine7_decomposizione_wolfram.wl, ordine7_forma_chiusa_wolfram.wl. *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "degua_results.wl"}]];
Get[FileNameJoin[{DirectoryName[$InputFileName], "..", "lib", "c7_karcher_kernel.wl"}]];

idx = Flatten[Table[{m, i, j}, {m, 3}, {i, 3}, {j, 3}], 2];
sym[m_, i_, j_] := If[i <= j, P[m, i, j], P[m, j, i]];
Fvec[expr_] := Table[With[{m = e[[1]], i = e[[2]], j = e[[3]]},
    If[i == j, Coefficient[expr, P[m, i, j]], Coefficient[expr, sym[m, i, j]]/2]], {e, idx}];
eps = LeviCivitaTensor[3];
gen = Table[-eps[[k]], {k, 3}];
id3 = IdentityMatrix[3];
kron3[A_, B_, C_] := KroneckerProduct[A, KroneckerProduct[B, C]];
Jtot = Table[kron3[gen[[k]], id3, id3] + kron3[id3, gen[[k]], id3] + kron3[id3, id3, gen[[k]]], {k, 3}];
casimir = -Sum[Jtot[[k]] . Jtot[[k]], {k, 3}];
symCons = Flatten[Table[If[i < j, UnitVector[27, Position[idx, {m, i, j}][[1, 1]]] - UnitVector[27, Position[idx, {m, j, i}][[1, 1]]], Nothing], {m, 3}, {i, 3}, {j, 3}], 2];
biaCons = Table[Sum[UnitVector[27, Position[idx, {m, m, j}][[1, 1]]], {m, 3}], {j, 3}];
Vbasis = Orthogonalize[NullSpace[Join[symCons, biaCons]]];
casV = Vbasis . casimir . Transpose[Vbasis];
spectrum = Sort[Tally[Eigenvalues[casV]]];
DeguaCheck["c7.bianchi_space_spin_3_2_1", "thm:main (ii)", "exact",
  Length[Vbasis] == 15 && spectrum === {{2, 3}, {6, 5}, {12, 7}}, spectrum];
proj[l_] := Module[{lam = l (l + 1), others}, others = DeleteCases[{12, 6, 2}, lam];
   Transpose[Vbasis] . (Dot @@ (Table[(casV - o IdentityMatrix[Length[Vbasis]])/(lam - o), {o, others}])) . Vbasis];
F = Expand[Fvec[d7K]];
complete = Simplify[Transpose[Vbasis] . Vbasis . F - (proj[3] . F + proj[2] . F + proj[1] . F)] === Table[0, 27];
DeguaCheck["c7.projections_complete", "thm:main (ii)", "exact", complete, ""];

(* closed form with the weights of the paper *)
T = Table[sym[m, i, j], {m, 3}, {i, 3}, {j, 3}];
symT = Table[(T[[i, j, k]] + T[[i, k, j]] + T[[j, i, k]] + T[[j, k, i]] + T[[k, i, j]] + T[[k, j, i]])/6, {i, 3}, {j, 3}, {k, 3}];
tau = Table[Sum[symT[[i, i, k]], {i, 3}], {k, 3}];
S = symT - Table[(KroneckerDelta[i, j] tau[[k]] + KroneckerDelta[i, k] tau[[j]] + KroneckerDelta[j, k] tau[[i]])/5, {i, 3}, {j, 3}, {k, 3}];
cyRaw = Table[Sum[eps[[i, k, l]] T[[k, l, j]], {k, 3}, {l, 3}], {i, 3}, {j, 3}]; CY = (cyRaw + Transpose[cyRaw])/2;
gradScal = Table[2 Sum[T[[m, i, i]], {i, 3}], {m, 3}];
shape = {a, b, c}; nn = {b c, a c, a b}; hh = a^2 + b^2 + c^2; nsq = nn . nn; dd = {b^2 - c^2, c^2 - a^2, a^2 - b^2};
third[k_, l_] := First[Complement[{1, 2, 3}, {k, l}]];
weightW[i_, j_, k_, w123_] := Module[{s = Sort[{i, j, k}]}, Which[
    s[[1]] == s[[3]], -nn[[i]] (hh - shape[[i]]^2)/150,
    s[[1]] == s[[2]], With[{kk = s[[1]], l = s[[3]]}, nn[[l]] (17 shape[[kk]]^2 + 7 shape[[third[kk, l]]]^2)/3600],
    s[[2]] == s[[3]], With[{kk = s[[2]], l = s[[1]]}, nn[[l]] (17 shape[[kk]]^2 + 7 shape[[third[kk, l]]]^2)/3600],
    True, w123]];
Y = Table[If[i == j, dd[[i]] (4 hh - shape[[i]]^2)/360, -nn[[third[i, j]]] dd[[third[i, j]]]/720], {i, 3}, {j, 3}];
w = Table[-nn[[k]] (2 hh + 3 shape[[k]]^2)/1200, {k, 3}];
closedForm[w123_] := a b c (Sum[weightW[i, j, k, w123] S[[i, j, k]], {i, 3}, {j, 3}, {k, 3}] + Tr[Y . CY] + w . gradScal);
bia = {P[1, 1, 1] -> -P[2, 1, 2] - P[3, 1, 3], P[1, 1, 2] -> -P[2, 2, 2] - P[3, 2, 3], P[1, 1, 3] -> -P[2, 2, 3] - P[3, 3, 3]};
DeguaCheck["c7.closed_form_matches_kernel", "thm:main (ii)", "exact",
  Together[(closedForm[(2 hh^2 - nsq)/360] - d7K) /. bia] === 0, ""];
DeguaCheck["c7.wrong_weight_rejected", "negative control", "exact",
  Together[(closedForm[(2 hh^2 + nsq)/360] - d7K) /. bia] =!= 0, ""];
Wt = Table[weightW[i, j, k, (2 hh^2 - nsq)/360], {i, 3}, {j, 3}, {k, 3}];
DeguaCheck["c7.weight_W_tracefree", "thm:main (ii)", "exact",
  Simplify[Table[Sum[Wt[[i, i, k]], {i, 3}], {k, 3}]] === {0, 0, 0}, ""];

(* remark after thm:main and cor:C7 (c): equal edges *)
eq = {a -> 1, b -> 1, c -> 1}; ncol = {1, 1, 1};
remark = Sum[S[[i, j, k]], {i, 3}, {j, 3}, {k, 3}]/24 + Sum[S[[k, k, k]], {k, 3}]/20 - 3/400 ncol . gradScal;
DeguaCheck["c7.equal_edges_formula", "remark after thm:main", "exact", Together[((d7K /. eq) - remark) /. bia] === 0, ""];
DeguaCheck["c7.equal_edges_no_cotton_york", "cor:C7 (c)", "exact", (Y /. eq) === ConstantArray[0, {3, 3}], Y /. eq];

(* cor:C7 (a): each isotypic summand is detected by some shape *)
onV3 = Simplify[(proj[3] . F) /. eq] =!= Table[0, 27];
onV1 = Simplify[(proj[1] . F) /. eq] =!= Table[0, 27];
onV2 = Simplify[(proj[2] . F) /. {a -> 1, b -> 2, c -> 1}] =!= Table[0, 27];
DeguaCheck["c7.every_spin_detected", "cor:C7 (a)", "exact", onV3 && onV1 && onV2, {onV3, onV2, onV1}];

DeguaFinish["c7_invariant_form"];
